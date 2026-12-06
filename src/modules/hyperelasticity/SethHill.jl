# Seth-Hill generalized strain family.
#
# Volumetric–deviatoric split with two integer exponents m (volumetric) and n
# (deviatoric).  Recovers neo-Hookean at m=n=1 and Hencky at m=n→0.
#
# Energy:
#   W_vol = (κ/4m²) [(Jᵐ−1)² + (J⁻ᵐ−1)²]
#   W_dev = (μ/4n²) [tr(C̄²ⁿ) + tr(C̄⁻²ⁿ) − 2 tr(C̄ⁿ) − 2 tr(C̄⁻ⁿ) + 6]
#   C̄ = J⁻²/³ C  (isochoric right Cauchy-Green tensor)
#
# PK1 stress: analytical.
# Material tangent: analytical.
#
# Properties layout (NP = 4): [κ, μ, Float64(m), Float64(n)]
# m and n are stored as Float64 in props but always used as Int inside functions.

"""
$(TYPEDEF)
"""
struct SethHill <: AbstractHyperelasticity
end

"""
$(TYPEDSIGNATURES)
"""
function initialize_props(::SethHill, inputs::Dict{String})
    ec = ElasticConstants(inputs)
    m  = get_real_property(inputs, "m", 1.0)
    n  = get_real_property(inputs, "n", 1.0)
    return [ec.κ, ec.μ, m, n]
end

num_properties(::SethHill) = 4

function property_names(::SethHill)
    return ["bulk modulus", "shear modulus", "m", "n"]
end

"""
$(TYPEDSIGNATURES)
"""
function helmholtz_free_energy(::SethHill, props, ∇u, θ)
    κ, μ   = props[1], props[2]
    m, n   = Int(props[3]), Int(props[4])

    F      = ∇u + one(typeof(∇u))
    J      = det(F)
    Jm     = J^m;  Jmm = 1.0 / Jm
    C      = tdot(F)
    Cbar   = symmetric(J^(-2/3) * C)

    Cbarn  = _matrix_function(x -> x^n,   Cbar)
    Cbarmn = _matrix_function(x -> x^(-n), Cbar)
    Cbar2n = _matrix_function(x -> x^(2n),  Cbar)
    Cbarm2n= _matrix_function(x -> x^(-2n), Cbar)

    W_vol = κ / (4m^2) * ((Jm - 1)^2 + (Jmm - 1)^2)
    W_dev = μ / (4n^2) * (tr(Cbar2n) + tr(Cbarm2n) - 2tr(Cbarn) - 2tr(Cbarmn) + 6)
    return W_vol + W_dev
end

function pk1_stress(::SethHill, props, ∇u, θ)
    κ, μ    = props[1], props[2]
    m, n    = Int(props[3]), Int(props[4])

    F       = ∇u + one(typeof(∇u))
    J       = det(F)
    Jm      = J^m;  J2m = Jm^2;  Jmm = 1.0 / Jm;  Jm2m = 1.0 / J2m

    C       = tdot(F)
    F_inv_T = inv(F)'
    Cbar    = symmetric(J^(-2/3) * C)
    Cbarmn  = _matrix_function(x -> x^(-n), Cbar)
    Cbarn   = _matrix_function(x -> x^n,    Cbar)
    Cbar2n  = _matrix_function(x -> x^(2n), Cbar)
    Cbarm2n = _matrix_function(x -> x^(-2n), Cbar)

    trCbarn   = tr(Cbarn);   trCbarmn  = tr(Cbarmn)
    trCbar2n  = tr(Cbar2n);  trCbarm2n = tr(Cbarm2n)

    P_vol = κ / (2m) * (J2m - Jm - Jm2m + Jmm) * F_inv_T

    scalar = (1 / 3) * (-trCbar2n + trCbarn + trCbarm2n - trCbarmn)
    combo  = Tensor{2, 3, eltype(Cbar2n), 9}(Cbar2n) - Tensor{2, 3, eltype(Cbarn), 9}(Cbarn) -
             Tensor{2, 3, eltype(Cbarm2n), 9}(Cbarm2n) + Tensor{2, 3, eltype(Cbarmn), 9}(Cbarmn)
    P_dev  = μ / n * (scalar * F_inv_T + F_inv_T ⋅ combo)

    return P_vol + P_dev
end

# Lagrangian moduli ℂ = 2∂S/∂C, pushed forward with _convect_tangent.
# With C̄ = J^(-2/3) C, G = ∂W_dev/∂C̄, h = G:C̄ and p = J ∂W_vol/∂J,
#   S     = (p − ⅔h) C⁻¹ + 2J^(-2/3) G
#   ℂ_vol = J p' C⁻¹⊗C⁻¹ − 2p C⁻¹⊙C⁻¹
#   ℂ_dev = 4J^(-2/3) 𝔾⊡𝔻 − (4/3) J^(-2/3) G⊗C⁻¹ − (4/3) C⁻¹⊗(∂h/∂C̄ ⊡ 𝔻) + (4/3) h C⁻¹⊙C⁻¹
# where 𝔾 = ∂G/∂C̄ and 𝔻 = ∂C̄/∂C = J^(-2/3)(𝕀 − ⅓ C⊗C⁻¹).
"""
$(TYPEDSIGNATURES)
"""
function material_tangent(::SethHill, props, ∇u, θ)
    κ, μ = props[1], props[2]
    m, n = Int(props[3]), Int(props[4])

    F    = ∇u + one(∇u)
    J    = det(F)
    C    = tdot(F)
    IC   = inv(C)
    Jm23 = J^(-2/3)
    Cbar = symmetric(Jm23 * C)

    # volumetric
    Jm  = J^m
    p   = κ / (2m) * (Jm^2 - Jm - 1 / Jm^2 + 1 / Jm)
    Jdp = κ / 2 * (2Jm^2 - Jm + 2 / Jm^2 - 1 / Jm)

    # deviatoric
    Ca, Cb, Cc, Cd = pow(Cbar, 2n - 1), pow(Cbar, -2n - 1), pow(Cbar, n - 1), pow(Cbar, -n - 1)
    G  = μ / (2n) * (Ca - Cb - Cc + Cd)
    h  = G ⊡ Cbar
    dh = μ * (Ca + Cb) - (μ / 2) * (Cc + Cd)
    𝔾  = μ / (2n) * (dpow(Cbar, 2n - 1) - dpow(Cbar, -2n - 1) - dpow(Cbar, n - 1) + dpow(Cbar, -n - 1))

    S = (p - 2h / 3) * IC + 2Jm23 * G

    ICxIC  = IC ⊗ IC
    ICodIC = 0.5 * (otimesu(IC, IC) + otimesl(IC, IC))
    𝔾𝔻     = Jm23 * (𝔾 - ((𝔾 ⊡ C) ⊗ IC) / 3)
    dh𝔻    = Jm23 * (dh - ((dh ⊡ C) / 3) * IC)

    ℂ = Jdp * ICxIC - 2p * ICodIC +
        4Jm23 * 𝔾𝔻 - (4 / 3) * Jm23 * (G ⊗ IC) - (4 / 3) * (IC ⊗ dh𝔻) + (4 / 3) * h * ICodIC

    return _convect_tangent(ℂ, S, F)
end

p_wave_modulus(::SethHill, props) = props[1] + 4 * props[2] / 3
