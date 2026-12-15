"""
$(TYPEDEF)
Phase field fracture model of OptimiSM's `PhaseFieldThreshold`, an AT1 type
regularization with tension-compression split of the volumetric energy
```math
\\psi = g(d)\\,\\mu\\,\\mathrm{dev}\\mathbf{E}:\\mathrm{dev}\\mathbf{E}
      + g_v\\,\\frac{\\kappa}{2}\\left(\\mathrm{tr}\\mathbf{E}\\right)^2
      + \\frac{3 G_c}{8}\\left(\\frac{d}{\\ell} + \\ell\\,\\nabla d\\cdot\\nabla d\\right)
```
with ``g(d) = (1 - k)(1 - d)^2 + k`` and ``g_v = g(d)`` in volumetric expansion,
``\\mathrm{tr}\\mathbf{E} > 0``, and ``g_v = 1`` otherwise. The strain is
the logarithmic strain ``\\mathbf{E} = \\frac{1}{2}\\ln\\mathbf{C}``, or the
linear strain with `finite_deformations = false`. The linear term in ``d``
gives an elastic threshold, so the phase must be bounded below by
``d \\ge 0`` in the solver.

Properties are the density, two elastic constants (see `ElasticConstants`),
"critical energy release rate" ``G_c``, "regularization length" ``\\ell``
and the optional "residual stiffness" ``k``, zero by default, which keeps a
fraction of the stiffness of fully damaged material.
"""
struct PhaseFieldThreshold{FiniteDeformations} <: AbstractPhaseFieldModel
end

"""
$(TYPEDSIGNATURES)
"""
function PhaseFieldThreshold(; finite_deformations::Bool = true)
    return PhaseFieldThreshold{finite_deformations}()
end

function initialize_props(::PhaseFieldThreshold, inputs::Dict{String})
    elastic_props = ElasticConstants(inputs)
    return [
        get_real_property(inputs, "density"),
        elastic_props.κ, elastic_props.μ,
        get_real_property(inputs, "critical energy release rate"),
        get_real_property(inputs, "regularization length"),
        get_real_property(inputs, "residual stiffness", 0.)
    ]
end

num_properties(::PhaseFieldThreshold) = 6
num_state_variables(::PhaseFieldThreshold) = 0

function property_names(::PhaseFieldThreshold)
    return [
        "density", "bulk modulus", "shear modulus",
        "critical energy release rate", "regularization length",
        "residual stiffness"
    ]
end

@inline _phase_field_strain(::PhaseFieldThreshold{true}, ∇u) = _hencky_strain(∇u)
@inline _phase_field_strain(::PhaseFieldThreshold{false}, ∇u) = symmetric(∇u)

# g(d) = (1 - k)(1 - d)² + k and its first two derivatives
@inline _phase_field_degradation(props, d) = (1 - props[6]) * (1 - d) * (1 - d) + props[6]
@inline _phase_field_degradation_d(props, d) = -2 * (1 - props[6]) * (1 - d)
@inline _phase_field_degradation_dd(props, d) = 2 * (1 - props[6])

# The strain energy splits as ψₑ = g(d) ψ⁺(E) + ψ⁻(E) with
#   ψ⁺ = μ devE:devE + χ κ/2 (trE)²,   ψ⁻ = (1 − χ) κ/2 (trE)²,
# χ = 1 in expansion (trE > 0) and 0 otherwise. Derivatives in d only act on g:
#   ∂ψ/∂d = g′ ψ⁺ + 3G_c/(8ℓ),   ∂²ψ/∂d² = g″ ψ⁺,   ∂T/∂d = g′ T⁺,
# with T = ∂ψₑ/∂E = g T⁺ + T⁻ and ℍ = ∂T/∂E = 2gμ 𝕀ᵈᵉᵛ + (gχ + 1 − χ) κ I⊗I.
@inline function _phase_field_split(model::PhaseFieldThreshold, props, ∇u)
    κ, μ = props[2], props[3]
    E = _phase_field_strain(model, ∇u)
    trE = tr(E)
    devE = dev(E)
    χ = ifelse(trE > 0, one(trE), zero(trE))
    ψ⁺ = μ * dcontract(devE, devE) + χ * κ * trE * trE / 2
    ψ⁻ = (1 - χ) * κ * trE * trE / 2
    T⁺ = 2 * μ * devE + χ * κ * trE * one(E)
    T⁻ = (1 - χ) * κ * trE * one(E)
    return E, χ, ψ⁺, ψ⁻, T⁺, T⁻
end

"""
Degraded strain energy density, the free energy without the regularization.
$(TYPEDSIGNATURES)
"""
function strain_energy_density(model::PhaseFieldThreshold, props, ∇u, d)
    _, _, ψ⁺, ψ⁻, _, _ = _phase_field_split(model, props, ∇u)
    return _phase_field_degradation(props, d) * ψ⁺ + ψ⁻
end

"""
Regularized crack surface density times ``G_c``.
$(TYPEDSIGNATURES)
"""
function phase_potential_density(::PhaseFieldThreshold, props, d, ∇d)
    Gc, l = props[4], props[5]
    return 3 * Gc / 8 * (d / l + l * dot(∇d, ∇d))
end

function helmholtz_free_energy(
    model::PhaseFieldThreshold,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    return strain_energy_density(model, props, ∇u, d) +
        phase_potential_density(model, props, d, ∇d)
end

# maps a stress conjugate to the strain measure to a PK1 like tensor; for
# E = ½ ln C the conjugate stress is coaxial with C, so S = C⁻¹ T as in Hencky
@inline function _phase_field_pk1(::PhaseFieldThreshold{true}, ∇u, T)
    F = ∇u + one(∇u)
    return F ⋅ (inv(tdot(F)) ⋅ T)
end

@inline function _phase_field_pk1(::PhaseFieldThreshold{false}, ∇u, T)
    return Tensor{2, 3, eltype(T), 9}(T)
end

@inline function _phase_field_tangent(::PhaseFieldThreshold{true}, ∇u, T, ℍ)
    return _log_strain_material_tangent(∇u + one(∇u), T, ℍ)
end

@inline function _phase_field_tangent(::PhaseFieldThreshold{false}, ∇u, T, ℍ)
    return Tensor{4, 3, eltype(ℍ), 81}(ℍ)
end

function pk1_stress(
    model::PhaseFieldThreshold,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    _, _, _, _, T⁺, T⁻ = _phase_field_split(model, props, ∇u)
    return _phase_field_pk1(model, ∇u, _phase_field_degradation(props, d) * T⁺ + T⁻)
end

function material_tangent(
    model::PhaseFieldThreshold,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    κ, μ = props[2], props[3]
    E, χ, _, _, T⁺, T⁻ = _phase_field_split(model, props, ∇u)
    g = _phase_field_degradation(props, d)
    I = one(E)
    IxI = I ⊗ I
    Isym = 0.5 * (otimesu(I, I) + otimesl(I, I))
    ℍ = 2 * g * μ * (Isym - IxI / 3) + (g * χ + 1 - χ) * κ * IxI
    return _phase_field_tangent(model, ∇u, g * T⁺ + T⁻, ℍ)
end

function phase_field_gradients(
    model::PhaseFieldThreshold,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    Gc, l = props[4], props[5]
    _, _, ψ⁺, _, T⁺, T⁻ = _phase_field_split(model, props, ∇u)
    g = _phase_field_degradation(props, d)
    dg = _phase_field_degradation_d(props, d)
    P = _phase_field_pk1(model, ∇u, g * T⁺ + T⁻)
    f = dg * ψ⁺ + 3 * Gc / (8 * l)
    q = (3 * Gc * l / 4) * ∇d
    return P, f, q
end

function phase_field_hessians(
    model::PhaseFieldThreshold,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    Gc, l = props[4], props[5]
    _, _, ψ⁺, _, T⁺, _ = _phase_field_split(model, props, ∇u)
    A = material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
    B = _phase_field_pk1(model, ∇u, _phase_field_degradation_d(props, d) * T⁺)
    c = _phase_field_degradation_dd(props, d) * ψ⁺
    h = zero(∇d)
    G = (3 * Gc * l / 4) * one(Tensor{2, 3, eltype(∇d), 9})
    return A, B, c, h, G
end

function p_wave_modulus(::PhaseFieldThreshold, props)
    κ, μ = props[2], props[3]
    return κ + 4 * μ / 3
end
