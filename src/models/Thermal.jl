"""
$(TYPEDEF)

Rigid heat conductor composed of a heat capacity module and a heat conduction module,
with ``\\psi = \\psi_c(\\theta)`` and referential heat flux ``\\mathbf{Q}(\\mathbf{F}, \\theta, \\nabla\\theta)``.
It carries no stress.

Properties: `["density", heat capacity props..., heat conduction props...]`.
"""
struct Thermal{C, F} <: AbstractHyperelasticModel
    heat_capacity_model::C
    heat_flux_model::F
end

function initialize_props(model::Thermal, inputs::Dict{String})
    return [
        get_real_property(inputs, "density"),
        initialize_props(model.heat_capacity_model, inputs)...,
        initialize_props(model.heat_flux_model, inputs)...
    ]
end

num_properties(model::Thermal) = num_properties(model.heat_capacity_model) + num_properties(model.heat_flux_model) + 1
num_state_variables(model::Thermal) = 0

# props layout: [ρ, heat capacity..., heat flux...]
@inline _heat_capacity_start(::Thermal) = 2
@inline _heat_flux_start(model::Thermal) = 2 + num_properties(model.heat_capacity_model)

function property_names(model::Thermal)
    return [
        "density",
        property_names(model.heat_capacity_model)...,
        property_names(model.heat_flux_model)...
    ]
end

function dissipation(
    model::Thermal,
    props, Z_old, Z_new, Δt, ∇u, θ, ∇θ
)
    props = module_props(model.heat_flux_model, props, _heat_flux_start(model))
    return dissipation(model.heat_flux_model, props, ∇u, θ, ∇θ)
end

function entropy(
    model::Thermal,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    props = module_props(model.heat_capacity_model, props, _heat_capacity_start(model))
    return entropy(model.heat_capacity_model, props, ∇u, θ)
end

function heat_capacity(
    model::Thermal,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    props = module_props(model.heat_capacity_model, props, _heat_capacity_start(model))
    return heat_capacity(model.heat_capacity_model, props, ∇u, θ)
end

function heat_flux(
    model::Thermal,
    props, Z_old, Z_new, Δt, ∇u, θ, ∇θ
)
    props = module_props(model.heat_flux_model, props, _heat_flux_start(model))
    return heat_flux(model.heat_flux_model, props, ∇u, θ, ∇θ)
end

function helmholtz_free_energy(
    model::Thermal,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    props = module_props(model.heat_capacity_model, props, _heat_capacity_start(model))
    return helmholtz_free_energy(model.heat_capacity_model, props, ∇u, θ)
end
