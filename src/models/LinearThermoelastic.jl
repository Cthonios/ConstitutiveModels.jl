"""
$(TYPEDEF)

Small-strain thermoelasticity composed of linear elasticity, a heat capacity,
Fourier's law and linear thermal expansion,

``\\psi = \\frac{1}{2}\\Lambda\\,tr\\left(\\mathbf{\\varepsilon}\\right)^2 + \\mu\\mathbf{\\varepsilon}:\\mathbf{\\varepsilon}
       - \\frac{c}{2\\theta_0}\\left(\\theta - \\theta_0\\right)^2 + \\left(\\theta - \\theta_0\\right)\\mathbf{M}:\\mathbf{\\varepsilon}``

Properties: `["density", heat capacity props..., heat conduction props..., thermal expansion props..., elastic props...]`.
"""
struct LinearThermoelastic{
    E <: LinearElasticity,
    C <: SimpleHeatCapacity,
    H <: FouriersLaw,
    T <: LinearThermalExpansion
} <: AbstractLinearElasticModel
    elastic_model::E
    heat_capacity_model::C
    heat_flux_model::H
    thermal_expansion_model::T
end

"""
$(TYPEDSIGNATURES)

Isotropic conduction and expansion by default.
"""
function LinearThermoelastic(
    ;
    elasticity_symmetry = nothing,
    heat_conduction_symmetry = Isotropy{2}(),
    thermal_expansion_symmetry = Isotropy{2}()
)
    return LinearThermoelastic(
        LinearElasticity(),
        SimpleHeatCapacity(),
        FouriersLaw(heat_conduction_symmetry),
        LinearThermalExpansion(thermal_expansion_symmetry)
    )
end

# props layout: [ρ, heat capacity..., heat flux..., thermal expansion..., elasticity...]
@inline _heat_capacity_start(::LinearThermoelastic) = 2
@inline _heat_flux_start(model::LinearThermoelastic) =
    _heat_capacity_start(model) + num_properties(model.heat_capacity_model)
@inline _thermal_expansion_start(model::LinearThermoelastic) =
    _heat_flux_start(model) + num_properties(model.heat_flux_model)
@inline _elastic_start(model::LinearThermoelastic) =
    _thermal_expansion_start(model) + num_properties(model.thermal_expansion_model)

function initialize_props(model::LinearThermoelastic, inputs::Dict{String})
    return [
        get_real_property(inputs, "density"),
        initialize_props(model.heat_capacity_model, inputs)...,
        initialize_props(model.heat_flux_model, inputs)...,
        initialize_props(model.thermal_expansion_model, inputs)...,
        initialize_props(model.elastic_model, inputs)...
    ]
end

num_properties(model::LinearThermoelastic) = 1 +
    num_properties(model.heat_capacity_model) +
    num_properties(model.heat_flux_model) +
    num_properties(model.thermal_expansion_model) +
    num_properties(model.elastic_model)
num_state_variables(::LinearThermoelastic) = 0

function property_names(model::LinearThermoelastic)
    return [
        "density",
        property_names(model.heat_capacity_model)...,
        property_names(model.heat_flux_model)...,
        property_names(model.thermal_expansion_model)...,
        property_names(model.elastic_model)...
    ]
end

function dissipation(
    model::LinearThermoelastic,
    props, Z_old, Z_new, Δt, ε, θ, ∇θ
)
    props_k = module_props(model.heat_flux_model, props, _heat_flux_start(model))
    return dissipation(model.heat_flux_model, props_k, ε, θ, ∇θ)
end

function heat_capacity(
    model::LinearThermoelastic,
    props, Z_old, Z_new, Δt, ε, θ, ∇θ
)
    return heat_capacity(model, props, Z_old, Z_new, Δt, ε, θ)
end

function heat_flux(
    model::LinearThermoelastic,
    props, Z_old, Z_new, Δt, ε, θ, ∇θ
)
    props_k = module_props(model.heat_flux_model, props, _heat_flux_start(model))
    return heat_flux(model.heat_flux_model, props_k, ε, θ, ∇θ)
end

# ψ = ψ_elastic(ε) + ψ_heat(θ) + (θ − θ₀) M:ε
function helmholtz_free_energy(
    model::LinearThermoelastic,
    props, Z_old, Z_new, Δt, ε, θ
)
    props_c = module_props(model.heat_capacity_model, props, _heat_capacity_start(model))
    props_t = module_props(model.thermal_expansion_model, props, _thermal_expansion_start(model))
    props_m = module_props(model.elastic_model, props, _elastic_start(model))
    ψ_m = helmholtz_free_energy(model.elastic_model, props_m, ε, θ)
    ψ_c = helmholtz_free_energy(model.heat_capacity_model, props_c, ε, θ)
    ψ_t = helmholtz_free_energy(model.thermal_expansion_model, props_t, ε, θ)
    return ψ_m + ψ_c + ψ_t
end

function p_wave_modulus(model::LinearThermoelastic, props)
    props_m = module_props(model.elastic_model, props, _elastic_start(model))
    return p_wave_modulus(model.elastic_model, props_m)
end
