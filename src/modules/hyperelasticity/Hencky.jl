"""
$(TYPEDEF)
"""
struct Hencky <: AbstractHyperelasticity
end

"""
$(TYPEDSIGNATURES)
"""
function initialize_props(::Hencky, inputs::Dict{String})
    elastic_props = ElasticConstants(inputs)
    return [elastic_props.κ, elastic_props.μ]
end

num_properties(::Hencky) = 2

function property_names(::Hencky)
    return ["bulk modulus", "shear modulus"]
end

# E = ½ ln C taken as a function of ∇u, so AD chains through the analytic
# derivative of ln C rather than through the eigen-decomposition.
@inline _hencky_strain(∇u) = 0.5 * symmetric(_log_C(∇u))

"""
``
\\psi = \\frac{1}{2}\\kappa tr\\left(\\mathbf{E}\\right)^2 +
        \\mu\\mathbf{E_0}:\\mathbf{E_0}
``
with ``\\mathbf{E} = \\frac{1}{2}\\ln\\mathbf{C}``
$(TYPEDSIGNATURES)
"""
function helmholtz_free_energy(::Hencky, props, ∇u, θ)
    κ, μ = props[1], props[2]
    E    = _hencky_strain(∇u)
    trE  = tr(E)
    devE = dev(E)
    return 0.5κ * trE * trE + μ * dcontract(devE, devE)
end

# For isotropic ψ, A = ∂ψ/∂E is coaxial with C, so S = A ⊡ ∂lnC/∂C = C⁻¹A.
"""
$(TYPEDSIGNATURES)
"""
function pk2_stress(::Hencky, props, ∇u, θ)
    κ, μ = props[1], props[2]
    F    = ∇u + one(∇u)
    C    = tdot(F)
    E    = _hencky_strain(∇u)
    A    = κ * tr(E) * one(C) + 2μ * dev(E)
    return inv(C) ⋅ A
end

"""
$(TYPEDSIGNATURES)
"""
function pk1_stress(model::Hencky, props, ∇u, θ)
    F = ∇u + one(∇u)
    S = pk2_stress(model, props, ∇u, θ)
    return F ⋅ S
end

# Lagrangian moduli ℂ = 2∂S/∂C with S = C⁻¹A and E = ½ ln C:
#   ℂ = C⁻¹ ⋅ (ℍ ⊡ ∂lnC/∂C) − (C⁻¹ ⊠ S + C⁻¹ ⊠̄ S)
# where ℍ = ∂A/∂E, (A ⊠ B)ᵢⱼₖₗ = AᵢₖBⱼₗ and (A ⊠̄ B)ᵢⱼₖₗ = AᵢₗBⱼₖ. The
# second term is 2(∂C⁻¹/∂C)A. Valid for any isotropic A(E), which is coaxial
# with C; returns ∂P/∂F.
@inline function _log_strain_material_tangent(F, A, ℍ)
    C  = tdot(F)
    IC = inv(C)
    S  = IC ⋅ A
    ℂ  = IC ⋅ (ℍ ⊡ dlog(C)) - (otimesu(IC, S') + otimesl(IC, S'))
    return _convect_tangent(ℂ, S, F)
end

"""
$(TYPEDSIGNATURES)
"""
function material_tangent(::Hencky, props, ∇u, θ)
    κ, μ = props[1], props[2]
    F    = ∇u + one(∇u)
    E    = _hencky_strain(∇u)
    I    = one(E)
    A    = κ * tr(E) * I + 2μ * dev(E)

    IxI  = I ⊗ I
    Isym = 0.5 * (otimesu(I, I) + otimesl(I, I))
    ℍ    = κ * IxI + 2μ * (Isym - IxI / 3)
    return _log_strain_material_tangent(F, A, ℍ)
end

p_wave_modulus(::Hencky, props) = props[1] + 4 * props[2] / 3
