"""
$(TYPEDEF)
Small strain phase field fracture model with ``J_2`` plasticity and linear
isotropic hardening, OptimiSM's `PhaseFieldThresholdPlastic`. With the
elastic strain ``\\boldsymbol{\\varepsilon}^e = \\boldsymbol{\\varepsilon} - \\boldsymbol{\\varepsilon}^p``
and the equivalent plastic strain ``\\bar{\\varepsilon}^p`` the incremental
potential is
```math
W = g(d)\\,\\mu\\,\\mathrm{dev}\\boldsymbol{\\varepsilon}^e:\\mathrm{dev}\\boldsymbol{\\varepsilon}^e
  + g_v\\,\\frac{\\kappa}{2}\\left(\\mathrm{tr}\\boldsymbol{\\varepsilon}\\right)^2
  + Y_0\\,\\bar{\\varepsilon}^p + \\frac{H}{2}\\left(\\bar{\\varepsilon}^p\\right)^2
  + \\frac{3 G_c}{8}\\left(\\frac{d}{\\ell} + \\ell\\,\\nabla d\\cdot\\nabla d\\right)
```
minimized over the plastic increment, with the degradation ``g`` and
``g_v`` of [`PhaseFieldThreshold`](@ref). The yield check uses the degraded
trial stress, so damage also softens the yield response.

Properties are the density, two elastic constants (see `ElasticConstants`),
"critical energy release rate" ``G_c``, "regularization length" ``\\ell``,
the optional "residual stiffness" ``k``, "yield stress" ``Y_0`` and
"hardening modulus" ``H``. The state is the plastic strain followed by the
equivalent plastic strain.
"""
struct PhaseFieldThresholdPlastic <: AbstractPhaseFieldModel
end

function initialize_props(::PhaseFieldThresholdPlastic, inputs::Dict{String})
    elastic_props = ElasticConstants(inputs)
    return [
        get_real_property(inputs, "density"),
        elastic_props.κ, elastic_props.μ,
        get_real_property(inputs, "critical energy release rate"),
        get_real_property(inputs, "regularization length"),
        get_real_property(inputs, "residual stiffness", 0.),
        get_real_property(inputs, "yield stress"),
        get_real_property(inputs, "hardening modulus")
    ]
end

num_properties(::PhaseFieldThresholdPlastic) = 8
num_state_variables(::PhaseFieldThresholdPlastic) = 7

function property_names(::PhaseFieldThresholdPlastic)
    return [
        "density", "bulk modulus", "shear modulus",
        "critical energy release rate", "regularization length",
        "residual stiffness", "yield stress", "hardening modulus"
    ]
end

function state_variable_names(::PhaseFieldThresholdPlastic)
    return [
        state_variable_names(SymmetricTensor{2, 3, Float64, 6}, "ep")...,
        "eqps"
    ]
end

@inline _state_value(x::ForwardDiff.Dual) = _state_value(ForwardDiff.value(x))
@inline _state_value(x::Real) = x

# Closed form radial return. With e = dev(ε - εᵖₙ), n̂ = e/‖e‖ and the flow
# direction N = √(3/2) n̂, the degraded trial stress is q = √6 gμ‖e‖ and
#   Δp = ⟨q - Y₀ - H pₙ⟩ / (3gμ + H),   dev εᵉ = (‖e‖ - √(3/2) Δp) n̂.
# The deviatoric stress is S n̂ with S = 2gμ(‖e‖ - √(3/2) Δp), and
#   ∂S/∂‖e‖ = 2gμH / (3gμ + H),   ∂Δp/∂g = μ(√6 ‖e‖ H + 3(Y₀ + H pₙ)) / (3gμ + H)²
# on the plastic branch; the elastic branch has Δp = 0.
@inline function _phase_field_return_map(::PhaseFieldThresholdPlastic, props, Z_old, ∇u, d)
    μ, Y0, H = props[3], props[7], props[8]
    ε = symmetric(∇u)
    T = eltype(ε)
    ε_p_old = SymmetricTensor{2, 3, eltype(Z_old), 6}(
        (Z_old[1], Z_old[2], Z_old[3], Z_old[4], Z_old[5], Z_old[6])
    )
    eqps_old = Z_old[7]
    e = dev(ε - ε_p_old)
    a = norm(e)
    n̂ = e / ifelse(a > 0, a, one(a))
    g = _phase_field_degradation(props, d)
    R = Y0 + H * eqps_old
    q = sqrt(T(6)) * g * μ * a
    plastic = q > R
    den = 3 * g * μ + H
    Δp = ifelse(plastic, (q - R) / ifelse(plastic, den, one(den)), zero(q))
    dΔp_dg = ifelse(plastic, μ * (sqrt(T(6)) * a * H + 3 * R) / ifelse(plastic, den * den, one(den)), zero(q))
    ae = a - sqrt(T(3) / T(2)) * Δp
    return ε, ε_p_old, eqps_old, n̂, a, ae, Δp, dΔp_dg, plastic
end

@inline function _phase_field_pack_state!(Z_new, ε_p_old, eqps_old, n̂, Δp)
    ε_p_new = ε_p_old + sqrt(3 / 2) * Δp * n̂
    for i in 1:6
        Z_new[i] = _state_value(ε_p_new.data[i])
    end
    Z_new[7] = _state_value(eqps_old + Δp)
    return nothing
end

# the energy as g ψ⁺ + ψ⁻ + ψᵖ, as for PhaseFieldThreshold, with the plastic
# hardening energy ψᵖ independent of d at fixed Δp
@inline function _phase_field_plastic_split(model::PhaseFieldThresholdPlastic, props, Z_old, Z_new, ∇u, d)
    κ, μ, Y0, H = props[2], props[3], props[7], props[8]
    ε, ε_p_old, eqps_old, n̂, a, ae, Δp, dΔp_dg, plastic = _phase_field_return_map(model, props, Z_old, ∇u, d)
    _phase_field_pack_state!(Z_new, ε_p_old, eqps_old, n̂, Δp)
    trε = tr(ε)
    χ = ifelse(trε > 0, one(trε), zero(trε))
    eqps = eqps_old + Δp
    ψ⁺ = μ * ae * ae + χ * κ * trε * trε / 2
    ψ⁻ = (1 - χ) * κ * trε * trε / 2
    ψᵖ = Y0 * eqps + H * eqps * eqps / 2
    return ε, n̂, a, ae, Δp, dΔp_dg, plastic, χ, ψ⁺, ψ⁻, ψᵖ
end

function helmholtz_free_energy(
    model::PhaseFieldThresholdPlastic,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    _, _, _, _, _, _, _, _, ψ⁺, ψ⁻, ψᵖ = _phase_field_plastic_split(model, props, Z_old, Z_new, ∇u, d)
    return _phase_field_degradation(props, d) * ψ⁺ + ψ⁻ + ψᵖ +
        phase_potential_density(model, props, d, ∇d)
end

"""
Regularized crack surface density times ``G_c``.
$(TYPEDSIGNATURES)
"""
function phase_potential_density(::PhaseFieldThresholdPlastic, props, d, ∇d)
    Gc, l = props[4], props[5]
    return 3 * Gc / 8 * (d / l + l * dot(∇d, ∇d))
end

@inline function _phase_field_plastic_stress(props, ε, n̂, ae, χ, g)
    κ, μ = props[2], props[3]
    trε = tr(ε)
    σ = 2 * g * μ * ae * n̂ + (g * χ + 1 - χ) * κ * trε * one(ε)
    return Tensor{2, 3, eltype(σ), 9}(σ)
end

function pk1_stress(
    model::PhaseFieldThresholdPlastic,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    ε, n̂, _, ae, _, _, _, χ, _, _, _ = _phase_field_plastic_split(model, props, Z_old, Z_new, ∇u, d)
    return _phase_field_plastic_stress(props, ε, n̂, ae, χ, _phase_field_degradation(props, d))
end

# ∂σ/∂ε = (S/‖e‖)(𝕀ᵈᵉᵛ - n̂⊗n̂) + ∂S/∂‖e‖ n̂⊗n̂ + (gχ + 1 - χ) κ I⊗I
function material_tangent(
    model::PhaseFieldThresholdPlastic,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    κ, μ, H = props[2], props[3], props[8]
    ε, n̂, a, ae, _, _, plastic, χ, _, _, _ = _phase_field_plastic_split(model, props, Z_old, Z_new, ∇u, d)
    g = _phase_field_degradation(props, d)
    S_a = ifelse(plastic, 2 * g * μ * H / (3 * g * μ + H), 2 * g * μ)
    S_over_a = ifelse(plastic, 2 * g * μ * ae / ifelse(plastic, a, one(a)), 2 * g * μ)
    I = one(ε)
    IxI = I ⊗ I
    Isym = 0.5 * (otimesu(I, I) + otimesl(I, I))
    nxn = n̂ ⊗ n̂
    C = S_over_a * (Isym - IxI / 3) + (S_a - S_over_a) * nxn + (g * χ + 1 - χ) * κ * IxI
    return Tensor{4, 3, eltype(C), 81}(C)
end

# by stationarity of the return map, ∂W/∂g = ψ⁺ at fixed Δp, and
#   ∂²W/∂g² = -2μ √(3/2) (‖e‖ - √(3/2) Δp) ∂Δp/∂g
function phase_field_gradients(
    model::PhaseFieldThresholdPlastic,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    Gc, l = props[4], props[5]
    ε, n̂, _, ae, _, _, _, χ, ψ⁺, _, _ = _phase_field_plastic_split(model, props, Z_old, Z_new, ∇u, d)
    g = _phase_field_degradation(props, d)
    P = _phase_field_plastic_stress(props, ε, n̂, ae, χ, g)
    f = _phase_field_degradation_d(props, d) * ψ⁺ + 3 * Gc / (8 * l)
    q = (3 * Gc * l / 4) * ∇d
    return P, f, q
end

function phase_field_hessians(
    model::PhaseFieldThresholdPlastic,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    κ, μ, Gc, l = props[2], props[3], props[4], props[5]
    ε, n̂, _, ae, _, dΔp_dg, _, χ, ψ⁺, _, _ = _phase_field_plastic_split(model, props, Z_old, Z_new, ∇u, d)
    T = eltype(ε)
    g = _phase_field_degradation(props, d)
    dg = _phase_field_degradation_d(props, d)
    A = material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
    dS_dg = 2 * μ * ae - 2 * g * μ * sqrt(T(3) / T(2)) * dΔp_dg
    dσ_dg = dS_dg * n̂ + χ * κ * tr(ε) * one(ε)
    B = Tensor{2, 3, eltype(dσ_dg), 9}(dg * dσ_dg)
    d2W_dg2 = -2 * μ * sqrt(T(3) / T(2)) * ae * dΔp_dg
    c = _phase_field_degradation_dd(props, d) * ψ⁺ + dg * dg * d2W_dg2
    h = zero(∇d)
    G = (3 * Gc * l / 4) * one(Tensor{2, 3, eltype(∇d), 9})
    return A, B, c, h, G
end

function p_wave_modulus(::PhaseFieldThresholdPlastic, props)
    κ, μ = props[2], props[3]
    return κ + 4 * μ / 3
end
