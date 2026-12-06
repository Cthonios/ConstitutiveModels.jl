"""
$(TYPEDEF)
"""
struct MooneyRivlin <: AbstractHyperelasticity
end

"""
$(TYPEDSIGNATURES)
"""
function initialize_props(::MooneyRivlin, inputs::Dict{String})
    ec = ElasticConstants(inputs)
    C1 = get_real_property(inputs, "C1", ec.μ / 2)  # default split of μ
    C2 = get_real_property(inputs, "C2", ec.μ / 2)
    return [ec.κ, C1, C2]
end

num_properties(::MooneyRivlin) = 3

function property_names(::MooneyRivlin)
    return ["bulk modulus", "C1", "C2"]
end

"""
``\\psi = \\frac{1}{2}\\left[\\frac{1}{2}\\left(J^2 - 1\\right) - \\ln J\\right]
        + C_1\\left(\\bar{I}_1 - 3\\right)
        + C_2\\left(\\bar{I}_2 - 3\\right)
``
$(TYPEDSIGNATURES)
"""
function helmholtz_free_energy(::MooneyRivlin, props, ∇u, θ)
    κ, C1, C2 = props[1], props[2], props[3]

    # kinematics
    I       = one(typeof(∇u))
    F       = ∇u + I
    J       = det(F)
    J_m_13  = 1. / cbrt(J)
    J_m_23  = J_m_13 * J_m_13
    C       = tdot(F)

    # invariants
    I1 = tr(C)
    I2 = 0.5 * (I1 * I1 - tr(C ⋅ C))
    I1_bar = J_m_23 * I1
    I2_bar = J_m_23 * J_m_23 * I2

    # energies
    ψ_vol = 0.5 * κ * (0.5 * (J^2 - 1) - safe_log(J))
    ψ_dev = C1 * (I1_bar - 3.0) + C2 * (I2_bar - 3.0)
    return ψ_vol + ψ_dev
end

"""
$(TYPEDSIGNATURES)
"""
function pk1_stress(::MooneyRivlin, props, ∇u, θ)
    κ, C1, C2 = props[1], props[2], props[3]

    # kinematics
    F       = ∇u + one(∇u)
    J       = det(F)
    J_m_13  = 1. / cbrt(J)
    J_m_23  = J_m_13 * J_m_13
    J_m_43  = J_m_23 * J_m_23
    C       = tdot(F)
    I1      = tr(C)
    I2      = 0.5 * (I1^2 - tr(C ⋅ C))
    F_inv_T = inv(F)'

    # constitutive
    P_vol = 0.5 * κ * (J * J - 1.) * F_inv_T
    P_dev = C1 * J_m_23 * (
        2.0 * F - 
        (2.0 / 3.0) * I1 * F_inv_T
    ) + C2 * J_m_43 * (
        2.0 * (I1 * F - F ⋅ C) - 
        (4.0 / 3.0) * I2 * F_inv_T
    )
    P = P_vol + P_dev
    return P
end


# Analytical material tangent ∂P/∂F.
#
# Lagrangian moduli ℂ = 2 ∂S/∂C, pushed forward via _convect_tangent.
#
# PK2 stress:
#   S = ½κ(J²−1)C⁻¹ + 2C₁J⁻²/³(I − I₁/3 C⁻¹)
#     + 2C₂J⁻⁴/³(I₁I − C − (2/3)I₂C⁻¹)
#
# Volumetric:  ℂ_vol = κ [ J²(C⁻¹⊗C⁻¹) − (J²−1)(C⁻¹⊙C⁻¹) ]
# I₁ term:     ℂ_1   = (4C₁J⁻²/³/3) [ I₁(C⁻¹⊗C⁻¹/3 + C⁻¹⊙C⁻¹) − I⊗C⁻¹ − C⁻¹⊗I ]
# I₂ term:     ℂ_2   = 4C₂J⁻⁴/³ [ I⊗I − 𝕀 − (2/3)I₁(I⊗C⁻¹ + C⁻¹⊗I)
#                                 + (2/3)(C⊗C⁻¹ + C⁻¹⊗C)
#                                 + (2/3)I₂(2/3 C⁻¹⊗C⁻¹ + C⁻¹⊙C⁻¹) ]
# where 𝕀 = I⊙I and (A⊙B)_{ijkl} = ½(A_{ik}B_{jl} + A_{il}B_{jk})
"""
$(TYPEDSIGNATURES)
"""
function material_tangent(::MooneyRivlin, props, ∇u, θ)
    κ, C1, C2 = props[1], props[2], props[3]
    F    = ∇u + one(∇u)
    J    = det(F)
    J2   = J * J
    C    = tdot(F)
    IC   = inv(C)
    I    = one(IC)
    I1   = tr(C)
    I2   = 0.5 * (I1 * I1 - tr(C ⋅ C))
    Jm23 = cbrt(J)^(-2)
    Jm43 = Jm23 * Jm23

    S = (0.5κ * (J2 - 1.0)) * IC +
        2.0C1 * Jm23 * (I - (I1 / 3.0) * IC) +
        2.0C2 * Jm43 * (I1 * I - C - (2.0 / 3.0) * I2 * IC)

    ICxIC  = IC ⊗ IC
    ICodIC = 0.5 * (otimesu(IC, IC) + otimesl(IC, IC))
    IodI   = 0.5 * (otimesu(I, I) + otimesl(I, I))
    IxIC   = I ⊗ IC + IC ⊗ I
    CxIC   = C ⊗ IC + IC ⊗ C

    ℂ_vol = κ * (J2 * ICxIC - (J2 - 1.0) * ICodIC)
    ℂ_1   = (4.0C1 * Jm23 / 3.0) * (I1 * (ICxIC / 3.0 + ICodIC) - IxIC)
    ℂ_2   = 4.0C2 * Jm43 * (
        I ⊗ I - IodI -
        (2.0 / 3.0) * I1 * IxIC +
        (2.0 / 3.0) * CxIC +
        (2.0 / 3.0) * I2 * ((2.0 / 3.0) * ICxIC + ICodIC)
    )

    ℂ = ℂ_vol + ℂ_1 + ℂ_2

    return _convect_tangent(ℂ, S, F)
end

p_wave_modulus(::MooneyRivlin, props) = props[1] + 4 * (props[2] + props[3]) / 3
