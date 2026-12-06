"""
$(TYPEDEF)
"""
struct ArrudaBoyce <: AbstractHyperelasticity
end

"""
$(TYPEDSIGNATURES)
"""
function initialize_props(::ArrudaBoyce, inputs::Dict{String})
    elastic_props = ElasticConstants(inputs)
    n = get_real_property(inputs, "n")
    return [elastic_props.κ, elastic_props.μ, sqrt(n)]
end

num_properties(::ArrudaBoyce) = 3

function property_names(::ArrudaBoyce)
    return ["bulk modulus", "shear modulus", "n"]
end

# using treloar approximation
# function _inverse_langevin_approx(y)
#     return 3 * y / (1 - (3 / 5 * y^2 + 36 / 175 * y^4 + 108 / 875 * y^6))
# end

# function _dinverse_langevin_approx(y)
#     return 13125 * (108 * y^6 + 108 * y^4 + 105 * y^2 + 175) /
#         (-108 * y^6 - 180 * y^4 - 525 * y^2 + 875)^2
# end

"""
``\\psi = \\frac{1}{2}\\kappa\\left[\\frac{1}{2}\\left(J^2 - 1\\right) - \\ln J\\right]
        + \\mu\\sqrt{n}\\left[\\beta\\lambda_c - \\sqrt{n}\\ln\\left(\\frac{\\sinh\\beta}{\\beta}\\right)\\right]``
with ``\\lambda_c = \\sqrt{\\bar{I}_1 / 3}`` and ``\\beta = \\mathcal{L}^{-1}\\left(\\lambda_c / \\sqrt{n}\\right)``
$(TYPEDSIGNATURES)
"""
function helmholtz_free_energy(::ArrudaBoyce, props, ∇u, θ)
    # unpack properties
    κ, μ, sqrt_n = props[1], props[2], props[3]

    # kinematics
    I       = one(typeof(∇u))
    F       = ∇u + I
    J       = det(F)
    J_m_13  = 1. / cbrt(J)
    J_m_23  = J_m_13 * J_m_13
    I_1_bar = tr(J_m_23 * tdot(F))
    λ_chain = sqrt(I_1_bar / 3)

    β = inverse_langevin_approximation(
        λ_chain / sqrt_n, 
        TreloarApproximation() # TODO make user input
    )

    # constitutive
    ψ_vol = 0.5 * κ * (0.5 * (J^2 - 1) - safe_log(J))
    ψ_dev = μ * sqrt_n * (β * λ_chain - sqrt_n * safe_log(sinh(β) / β))
    ψ = ψ_vol + ψ_dev
    return ψ
end

# Derivatives of ψ_dev with respect to Ī₁, through λ_c = √(Ī₁/3) and y = λ_c/√n.
# With β = ℒ⁻¹(y) approximated, ℒ(β) ≠ y exactly, so the residual ε = y − ℒ(β)
# is kept to stay consistent with the energy:
#   ∂ψ_dev/∂λ_c   = μ√n (β + β'ε)
#   ∂²ψ_dev/∂λ_c² = μ (β' + β''ε + β'(1 − ℒ'(β)β')),   ℒ'(β) = 1/β² − 1/sinh²β
# For an exact inverse this reduces to ψ₁ = μβ/(6y), i.e. NeoHookean with μ → 2ψ₁.
function _arruda_boyce_derivatives(μ, sqrt_n, I_1_bar)
    m   = TreloarApproximation()
    ℒ⁻¹ = z -> inverse_langevin_approximation(z, m)
    dℒ⁻¹ = z -> ForwardDiff.derivative(ℒ⁻¹, z)

    λc  = sqrt(I_1_bar / 3)
    y   = λc / sqrt_n
    β   = ℒ⁻¹(y)
    dβ  = dℒ⁻¹(y)
    d2β = ForwardDiff.derivative(dℒ⁻¹, y)
    ε   = y - (coth(β) - 1 / β)
    dℒ  = 1 / β^2 - 1 / sinh(β)^2

    ψ_λ  = μ * sqrt_n * (β + dβ * ε)
    ψ_λλ = μ * (dβ + d2β * ε + dβ * (1 - dℒ * dβ))

    ψ1  = ψ_λ / (6 * λc)
    ψ11 = ψ_λλ / (36 * λc^2) - ψ_λ / (36 * λc^3)
    return ψ1, ψ11
end

"""
$(TYPEDSIGNATURES)
"""
function pk1_stress(::ArrudaBoyce, props, ∇u, θ)
    κ, μ, sqrt_n = props[1], props[2], props[3]

    F       = ∇u + one(∇u)
    J       = det(F)
    Jm23    = cbrt(J)^(-2)
    I_1     = tr(tdot(F))
    F_inv_T = inv(F)'
    ψ1, _   = _arruda_boyce_derivatives(μ, sqrt_n, Jm23 * I_1)

    P = 0.5 * κ * (J * J - 1.) * F_inv_T +
        2. * ψ1 * Jm23 * (F - (1. / 3.) * I_1 * F_inv_T)
    return P
end

# Lagrangian moduli ℂ = 2 ∂S/∂C with D = ∂Ī₁/∂C = J⁻²/³(I − tr(C)/3 C⁻¹):
#   ℂ_vol = κ [ J²(C⁻¹⊗C⁻¹) − (J²−1)(C⁻¹⊙C⁻¹) ]
#   ℂ_dev = 4ψ₁₁ D⊗D + (4ψ₁J⁻²/³/3) [ tr(C)(C⁻¹⊗C⁻¹/3 + C⁻¹⊙C⁻¹) − I⊗C⁻¹ − C⁻¹⊗I ]
"""
$(TYPEDSIGNATURES)
"""
function material_tangent(::ArrudaBoyce, props, ∇u, θ)
    κ, μ, sqrt_n = props[1], props[2], props[3]

    F    = ∇u + one(∇u)
    J    = det(F)
    J2   = J * J
    C    = tdot(F)
    IC   = inv(C)
    I2   = one(IC)
    trC  = tr(C)
    Jm23 = cbrt(J)^(-2)
    D    = Jm23 * (I2 - (trC / 3.0) * IC)

    ψ1, ψ11 = _arruda_boyce_derivatives(μ, sqrt_n, Jm23 * trC)

    S = (0.5κ * (J2 - 1.0)) * IC + 2.0 * ψ1 * D

    ICxIC  = IC ⊗ IC
    ICodIC = 0.5 * (otimesu(IC, IC) + otimesl(IC, IC))
    ℂ_vol  = κ * (J2 * ICxIC - (J2 - 1.0) * ICodIC)
    ℂ_dev  = 4.0 * ψ11 * (D ⊗ D) + (4.0 * ψ1 * Jm23 / 3.0) * (
        trC * (ICxIC / 3.0 + ICodIC) -
        IC ⊗ I2 -
        I2 ⊗ IC
    )

    ℂ = ℂ_vol + ℂ_dev

    return _convect_tangent(ℂ, S, F)
end

p_wave_modulus(::ArrudaBoyce, props) = props[1] + 4 * props[2] / 3
