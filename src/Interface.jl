struct UnImplementedMethodError <: Exception
    msg::String
end

function Base.showerror(io::IO, err::UnImplementedMethodError)
    print(io, err.msg)
end

abstract type AbstractConstitutive end

# expected interface
function initialize_props end
function initialize_state end
function num_properties end
function num_state_variables end
"""
defines the property names that will be read in by the default
``initialize_props`` method.
"""
function property_names end
function state_variable_names end

# defaults
"""
Default props constructor to just use property_names
with no defaults. Supports sampling.
"""
function initialize_props(c::AbstractConstitutive, inputs::Dict{String})
    prop_names = property_names(c)
    return map(x -> get_real_property(inputs, x), prop_names)
end

"""
Default state constructor to just return zeros
"""
function initialize_state(c::AbstractConstitutive)
    return zeros(num_state_variables(c))
end
num_properties(model::AbstractConstitutive) = throw(UnImplementedMethodError("Need to implement num_properties method $(typeof(model))."))
num_state_variables(model::AbstractConstitutive) = throw(UnImplementedMethodError("Need to implement num_state_variables method for $(typeof(model))"))
function property_names(c::AbstractConstitutive)
    throw(UnImplementedMethodError("property_names method needs to be implemented for $(typeof(c))"))
end
"""
Return human-readable names for each state variable, in storage order.
Default fallback generates generic names: ["state_1", "state_2", ...].
Models should override this to provide meaningful names.
"""
function state_variable_names(c::AbstractConstitutive)
    return ["state_$i" for i in 1:num_state_variables(c)]
end

"""
for constitutive models which may or may not
be composed of consititutive modules
this interface introduces the expected minimum method inputs of
method(model, props, Z_old, Z_new, Δt)
where model is the model, props is the array of props for this model,
Z_old and Z_new are the old and new state variables and Δt is the time step
"""
abstract type AbstractConstitutiveModel <: AbstractConstitutive end

# minimum interface:
# all models must possess at minimum a density property for now
# this may change in the future to require a density "module"
# for now the first property must be a Lagrangian-frame density value
function density(
    ::AbstractConstitutiveModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return props[1]
end

function dissipation end
function heat_flux end

# below types differentiate between the expected kinematic input for models
# 1. hyperelastic expects the displacement gradient
# 2. hypoelastic expects the velocity gradient and previous stress
# 3. linear elastic expects the linear strain tensor rather than displacement gradient

"""
this adds additional interface expectations
method(model, props, Z_old, Z_new, Δt, ∇u, θ, args...)
"""
abstract type AbstractHyperelasticModel <: AbstractConstitutiveModel end
"""
this add additional interface expections
method(model, props, Z_old, Z_new, Δt, ∇v, θ, σ_old, args...)
"""
abstract type AbstractHypoelasticModel <: AbstractConstitutiveModel end
"""
this adds additional interface expectations
method(model, props, Z_old, Z_new, Δt, ε, θ, args...)
"""
abstract type AbstractLinearElasticModel <: AbstractHyperelasticModel end

# some AD defaults
function entropy(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return -Tensors.gradient(z -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, ∇u, z, args...
    ), θ)
end

function heat_capacity(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return θ * Tensors.gradient(z -> entropy(
        model, props, Z_old, Z_new, Δt, ∇u, z, args...
    ), θ)
end

function material_tangent(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return Tensors.gradient(z -> pk1_stress(
        model, props, Z_old, Z_new, Δt, z, θ, args...
    ), ∇u)
end

"""
    pk1_stress_and_material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, args...)

The first Piola–Kirchhoff stress and the material tangent at one state, as the
pair `(P, A)`, with the internal variables written to `Z_new` as by
`pk1_stress`.  The default calls `pk1_stress` and `material_tangent`.  A model
whose tangent evaluates the stress on the way, such as the return map of a
plasticity model, returns both from one evaluation, which halves the number of
return maps of a caller that needs both.
"""
function pk1_stress_and_material_tangent(
    model::AbstractConstitutiveModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    P = pk1_stress(model, props, Z_old, Z_new, Δt, ∇u, θ, args...)
    A = material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, args...)
    return P, A
end

function pk1_stress(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return Tensors.gradient(z -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, z, θ, args...
    ), ∇u)
end

function pk1_stress_temperature_modulus(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    return Tensors.gradient(z -> pk1_stress(
        model, props, Z_old, Z_new, Δt, ∇u, z, args...
    ), θ)
end

# some default methods, may not always make sense?
function cauchy_stress(
    model::AbstractHyperelasticModel,
    props, Z_old, Z_new, Δt, ∇u, θ, args...
)
    F = ∇u + one(∇u)
    J = det(F)
    P = pk1_stress(model, props, Z_old, Z_new, Δt, ∇u, θ, args...)
    return (1 / J) * dot(P, transpose(F))
end

# linear model defaults
function cauchy_stress(
    model::AbstractLinearElasticModel,
    props, Z_old, Z_new, Δt, ε, θ, args...
)
    return Tensors.gradient(z -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, z, θ, args...
    ), ε)
end

function cauchy_stress_temperature_modulus(
    model::AbstractLinearElasticModel,
    props, Z_old, Z_new, Δt, ε, θ, args...
)
    return Tensors.gradient(z -> cauchy_stress(
        model, props, Z_old, Z_new, Δt, ε, z, args...
    ), θ)
end

function spatial_tangent(
    model::AbstractLinearElasticModel,
    props, Z_old, Z_new, Δt, ε, θ, args...
)
    return Tensors.gradient(z -> cauchy_stress(
        model, props, Z_old, Z_new, Δt, z, θ, args...
    ), ε)
end

# ---------------------------------------------------------------------------
# Volumetric-isochoric split
# ---------------------------------------------------------------------------
#
# A model has an exact volumetric-isochoric split when its stored energy is
#
#     W(F) = W_vol(θ(J)) + W_iso(F̄),   F̄ = J^{-1/3} F,   J = det F,
#
# with W_vol quadratic in a volumetric strain measure θ(J) that vanishes with
# unit slope at J = 1,
#
#     W_vol(θ) = κ/2 θ²,   p = ∂W_vol/∂θ = κ θ,
#
# so that κ is the bulk modulus.  Such a model exposes the two parts
# separately: a mixed element replaces θ by its projection onto an
# element-wise polynomial space and adds the volumetric response back at the
# projected strain (the mean-dilatation formulation), which requires the
# isochoric response alone, evaluated at the pointwise deformation, and the
# scalar functions θ(J), θ'(J) and κ.  Internal variables are updated by the
# isochoric functions exactly as by the full ones.
#
# The volumetric first Piola-Kirchhoff stress that completes the split is
# p θ'(J) J F^{-T}, and the full stress is the sum of the two parts.

"""
Whether the model has an exact volumetric-isochoric split with a quadratic
volumetric energy (see the comment above).  Models with the split implement
`volumetric_strain`, `volumetric_strain_derivative`,
`volumetric_strain_second_derivative`, `bulk_modulus`,
`isochoric_helmholtz_free_energy`, `isochoric_pk1_stress` and
`isochoric_material_tangent`.
$(TYPEDSIGNATURES)
"""
has_volumetric_isochoric_split(::AbstractConstitutiveModel) = false

"""
The volumetric strain measure θ(J) of a model with the split.
"""
function volumetric_strain end

"""
The derivative θ'(J) of the volumetric strain measure.
"""
function volumetric_strain_derivative end

"""
The second derivative θ''(J) of the volumetric strain measure.
"""
function volumetric_strain_second_derivative end

"""
The bulk modulus κ of a model with the split, from its property vector.
"""
function bulk_modulus end

"""
The isochoric part W_iso(F̄) of the stored energy; same arguments as
`helmholtz_free_energy`.
"""
function isochoric_helmholtz_free_energy end

"""
The isochoric part of the first Piola-Kirchhoff stress; same arguments as
`pk1_stress`.
"""
function isochoric_pk1_stress end

"""
The isochoric part of the material tangent ∂P/∂∇u; same arguments as
`material_tangent`.
"""
function isochoric_material_tangent end

# for constitutive "modules"
abstract type AbstractConstitutiveModule <: AbstractConstitutive end

@inline function module_props(
    mod::AbstractConstitutiveModule,
    props,
    start_index::Int
)
    NP = num_properties(mod)
    indices = start_index:(start_index + NP - 1)
    return SVector{NP, eltype(props)}(@views props[indices])
end

@inline function module_props(
    mod::AbstractMaterialSymmetry,
    props,
    start_index::Int
)
    NP = num_properties(mod)
    indices = start_index:(start_index + NP - 1)
    return SVector{NP, eltype(props)}(@views props[indices])
end

# do we really need the below?
abstract type AbstractKinematics end
struct DisplacementGradient <: AbstractKinematics
end
struct LinearStrain <: AbstractKinematics
end
struct VelocityGradient <: AbstractKinematics
end

kinematics(::AbstractHyperelasticModel) = DisplacementGradient()
kinematics(::AbstractHypoelasticModel) = VelocityGradient()
kinematics(::AbstractLinearElasticModel) = LinearStrain()

# some helpers for whether we need certain inputs
requires_temperature_gradient(_) = false
requires_temperature_gradient(::typeof(dissipation)) = true
requires_temperature_gradient(::typeof(heat_flux)) = true
# ---------------------------------------------------------------------------
# Phase field fracture
"""
A phase field fracture model, with a free energy density
``\\psi(\\nabla\\mathbf{u}, d, \\nabla d)`` in the displacement gradient, a
scalar phase (damage) ``d`` and its gradient, and methods called as
`method(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)`.
[`phase_field_gradients`](@ref) returns the first derivatives
```math
\\mathbf{P} = \\frac{\\partial\\psi}{\\partial\\nabla\\mathbf{u}}, \\quad
f = \\frac{\\partial\\psi}{\\partial d}, \\quad
\\mathbf{q} = \\frac{\\partial\\psi}{\\partial\\nabla d}
```
and [`phase_field_hessians`](@ref) the second derivatives
```math
\\mathbb{A} = \\frac{\\partial^2\\psi}{\\partial\\nabla\\mathbf{u}\\,\\partial\\nabla\\mathbf{u}}, \\quad
\\mathbf{B} = \\frac{\\partial^2\\psi}{\\partial\\nabla\\mathbf{u}\\,\\partial d}, \\quad
c = \\frac{\\partial^2\\psi}{\\partial d^2}, \\quad
\\mathbf{h} = \\frac{\\partial^2\\psi}{\\partial d\\,\\partial\\nabla d}, \\quad
\\mathbf{G} = \\frac{\\partial^2\\psi}{\\partial\\nabla d\\,\\partial\\nabla d}
```
The coupling ``\\partial^2\\psi/\\partial\\nabla\\mathbf{u}\\,\\partial\\nabla d``
is assumed to vanish, as it does when the gradient term only regularizes
the crack surface. Only `helmholtz_free_energy` is required: `pk1_stress`,
`material_tangent` and both methods above default to AD, and a model can
override any of them with analytic expressions.
"""
abstract type AbstractPhaseFieldModel <: AbstractHyperelasticModel end

"""
The free energy density without the phase regularization.
"""
function strain_energy_density end

"""
The phase regularization part of the free energy density, ``G_c`` times the
crack surface density.
"""
function phase_potential_density end

"""
`(P, f, q)`, the derivatives of the free energy density with respect to
``\\nabla u``, ``d`` and ``\\nabla d``.
$(TYPEDSIGNATURES)
"""
function phase_field_gradients(
    model::AbstractPhaseFieldModel,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    P = pk1_stress(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
    f = Tensors.gradient(z -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, ∇u, θ, z, ∇d
    ), d)
    q = Tensors.gradient(z -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, ∇u, θ, d, z
    ), ∇d)
    return P, f, q
end

"""
`(𝔸, B, c, h, G)`, the second derivatives of the free energy density, see
[`AbstractPhaseFieldModel`](@ref).
$(TYPEDSIGNATURES)
"""
function phase_field_hessians(
    model::AbstractPhaseFieldModel,
    props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d
)
    A = material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
    B = Tensors.gradient(z -> pk1_stress(
        model, props, Z_old, Z_new, Δt, ∇u, θ, z, ∇d
    ), d)
    f(z, g) = Tensors.gradient(y -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, ∇u, θ, y, g
    ), z)
    q(z, g) = Tensors.gradient(y -> helmholtz_free_energy(
        model, props, Z_old, Z_new, Δt, ∇u, θ, z, y
    ), g)
    c = Tensors.gradient(z -> f(z, ∇d), d)
    h = Tensors.gradient(g -> f(d, g), ∇d)
    G = Tensors.gradient(g -> q(d, g), ∇d)
    return A, B, c, h, G
end
