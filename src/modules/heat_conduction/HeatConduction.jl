abstract type AbstractHeatConduction <: AbstractConstitutiveModule end

# ∇θ is the referential gradient. The spatial gradient is F⁻ᵀ∇θ, and the
# Piola pull-back of a flux q is J F⁻¹ q, so for q = −k F⁻ᵀ∇θ the referential
# flux is Q = −J F⁻¹ k F⁻ᵀ ∇θ, which is −k J C⁻¹ ∇θ for isotropic k.
function _pull_back_conductivity(∇u::Tensor{2, 3, T, 9}, k) where T <: Number
    F = ∇u + one(∇u)
    F_inv = inv(F)
    return det(F) * symmetric(F_inv ⋅ k ⋅ F_inv')
end

# linear kinematics
_pull_back_conductivity(::SymmetricTensor{2, 3, T, 6}, k) where T <: Number = k

num_state_variables(::AbstractHeatConduction) = 0

# expected interface

# TODO setup expected "tangent" interface.
# function conductivity end

function dissipation(::AbstractHeatConduction, props, ∇u, θ, ∇θ)
    throw(UnImplementedMethodError("Need to implement dissipation method for heat conduction module."))
end

function heat_flux(::AbstractHeatConduction, props, ∇u, θ, ∇θ)
    throw(UnImplementedMethodError("Need to implement heat_flux method for heat conduction module."))
end

# implementations below

"""
$(TYPEDEF)

Fourier's law ``\\mathbf{q} = -\\mathbf{k}\\nabla_x\\theta`` in the current configuration,
with the conductivity ``\\mathbf{k}`` given by a second-order material symmetry
(only `Isotropy{2}` for now, ``\\mathbf{k} = k\\mathbf{I}``).

Properties: `["thermal conductivity"]`.
"""
struct FouriersLaw{S <: AbstractMaterialSymmetry{2}} <: AbstractHeatConduction
    symmetry::S

    function FouriersLaw(symmetry = Isotropy{2}())
        new{typeof(symmetry)}(symmetry)
    end
end

num_properties(model::FouriersLaw) = num_properties(model.symmetry)

function property_names(model::FouriersLaw)
    if isa(model.symmetry, Isotropy{2})
        return property_names(model.symmetry, ["thermal conductivity"])
    else
        @assert false "Currently unsupported material symmetry type $(model.symmetry)"
    end
end

"""
$(TYPEDSIGNATURES)

``\\mathcal{D} = -\\frac{1}{\\theta^2}\\mathbf{Q}\\cdot\\nabla\\theta \\geq 0``
"""
function dissipation(model::FouriersLaw, props, kin, θ, ∇θ)
    q = heat_flux(model, props, kin, θ, ∇θ)
    return -(1 / (θ * θ)) * dot(q, ∇θ)
end

"""
$(TYPEDSIGNATURES)

For a displacement gradient `kin` and referential temperature gradient ``\\nabla\\theta``,
the referential flux ``\\mathbf{Q} = -J\\mathbf{F}^{-1}\\mathbf{k}\\mathbf{F}^{-T}\\nabla\\theta``,
which is ``-kJ\\mathbf{C}^{-1}\\nabla\\theta`` for isotropy. For a small strain `kin`,
``\\mathbf{q} = -\\mathbf{k}\\nabla\\theta``.
"""
function heat_flux(model::FouriersLaw, props, kin, θ, ∇θ)
    k = _pull_back_conductivity(kin, as_tensor(model.symmetry, props))
    return -dot(k, ∇θ)
end
