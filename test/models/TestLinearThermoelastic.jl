const _lte_inputs = Dict(
    "density"                          => 7.8,
    "Young's modulus"                  => 200e3,
    "Poisson's ratio"                  => 0.3,
    "coefficient of thermal expansion" => 1.2e-5,
    "reference temperature"            => 300.0,
    "specific heat capacity"           => 2.5,
    "thermal conductivity"             => 4.0
)
const _lte_ec = ElasticConstants(_lte_inputs)
const _lte_α = 1.2e-5
const _lte_β = -3 * _lte_ec.κ * _lte_α
const _lte_θ_0, _lte_c, _lte_k = 300.0, 2.5, 4.0
const _lte_props = initialize_props(LinearThermoelastic(), _lte_inputs)

const _lte_εs = (
    zero(SymmetricTensor{2, 3, Float64, 6}),
    SymmetricTensor{2, 3, Float64, 6}((1e-3, -2e-3, 5e-4, 3e-3, 0.0, -1e-3)),
    SymmetricTensor{2, 3, Float64, 6}((2e-3, 0.0, 0.0, 0.0, 0.0, 0.0))
)
const _lte_θs = (250.0, 300.0, 410.0)
const _lte_∇θs = (Vec{3, Float64}((1.0, 2.0, 3.0)), Vec{3, Float64}((-4.0, 0.5, 0.0)))

# the model's pieces, evaluated as standalone modules
_lte_ψ_modules(ε, θ) =
    helmholtz_free_energy(LinearElasticity(), [_lte_ec.λ, _lte_ec.μ], ε, θ) +
    helmholtz_free_energy(CM.SimpleHeatCapacity(), [_lte_θ_0, _lte_c], ε, θ) +
    helmholtz_free_energy(LinearThermalExpansion(Isotropy{2}()), [_lte_θ_0, _lte_β], ε, θ)
_lte_σ_modules(ε, θ) =
    cauchy_stress(LinearElasticity(), [_lte_ec.λ, _lte_ec.μ], ε, θ) +
    cauchy_stress(LinearThermalExpansion(Isotropy{2}()), [_lte_θ_0, _lte_β], ε, θ)
_lte_η_modules(ε, θ) =
    entropy(CM.SimpleHeatCapacity(), [_lte_θ_0, _lte_c], ε, θ) +
    entropy(LinearThermalExpansion(Isotropy{2}()), [_lte_θ_0, _lte_β], ε, θ)

function test_linear_thermoelastic_construction()
    model = LinearThermoelastic()
    @test model.elastic_model isa LinearElasticity
    @test model.heat_capacity_model isa CM.SimpleHeatCapacity
    @test model.heat_flux_model isa FouriersLaw{Isotropy{2}}
    @test model.thermal_expansion_model isa LinearThermalExpansion{Isotropy{2}}
    @test 0 == num_state_variables(model)
    @test isempty(initialize_state(model))
end

# layout: [ρ, heat capacity..., heat flux..., thermal expansion..., elasticity...]
function test_linear_thermoelastic_props()
    model = LinearThermoelastic()
    props = initialize_props(model, _lte_inputs)
    @test props ≈ [7.8, _lte_θ_0, _lte_c, _lte_k, _lte_θ_0, _lte_β, _lte_ec.λ, _lte_ec.μ]
    @test 8 == num_properties(model)
    @test length(props) == num_properties(model)
    @test [
        "density",
        "reference temperature", "specific heat capacity",
        "thermal conductivity",
        "reference temperature", "β",
        "Lamé's first constant", "shear modulus"
    ] == property_names(model)
end

function test_linear_thermoelastic_free_energy_and_stress()
    model = LinearThermoelastic()
    props = _lte_props
    Z = zeros(0)
    Λ, μ, β = _lte_ec.λ, _lte_ec.μ, _lte_β
    I = one(SymmetricTensor{2, 3, Float64, 6})
    @test helmholtz_free_energy(model, props, Z, Z, 0.0, _lte_εs[1], _lte_θ_0) == 0.0
    @test CM.density(model, props, Z, Z, 0.0, _lte_εs[1], _lte_θ_0) == 7.8
    for ε in _lte_εs, θ in _lte_θs
        ψ = helmholtz_free_energy(model, props, Z, Z, 0.0, ε, θ)
        σ = cauchy_stress(model, props, Z, Z, 0.0, ε, θ)
        @test ψ ≈ _lte_ψ_modules(ε, θ)
        @test σ ≈ _lte_σ_modules(ε, θ)
        @test σ ≈ Λ * tr(ε) * I + 2μ * ε + β * (θ - _lte_θ_0) * I
        @test spatial_tangent(model, props, Z, Z, 0.0, ε, θ) ≈ Λ * I ⊗ I + 2μ * one(SymmetricTensor{4, 3, Float64})
        @test CM.cauchy_stress_temperature_modulus(model, props, Z, Z, 0.0, ε, θ) ≈ β * I
    end
    @test p_wave_modulus(model, props) ≈ Λ + 2μ
end

# the free thermal strain ε = α(θ − θ₀)I is stress free, full constraint gives
# σ = −3κα(θ − θ₀)I, and uniaxial strain at θ₀ is pure linear elasticity
function test_linear_thermoelastic_thermal_strain()
    model = LinearThermoelastic()
    props = _lte_props
    Z = zeros(0)
    I = one(SymmetricTensor{2, 3, Float64, 6})
    κ = _lte_ec.κ
    for θ in _lte_θs
        ε_free = _lte_α * (θ - _lte_θ_0) * I
        @test norm(cauchy_stress(model, props, Z, Z, 0.0, ε_free, θ)) <= 1e-8 * κ * _lte_α * max(abs(θ - _lte_θ_0), 1.0)
        @test cauchy_stress(model, props, Z, Z, 0.0, zero(I), θ) ≈ -3κ * _lte_α * (θ - _lte_θ_0) * I
    end
    motion = UniaxialStrain(t -> 1 + 0.005t)
    for t in (0.25, 0.5, 1.0)
        ε = linear_strain(motion, t)
        σ = cauchy_stress(model, props, Z, Z, 0.0, ε, _lte_θ_0)
        @test σ[1, 1] ≈ (_lte_ec.λ + 2_lte_ec.μ) * ε[1, 1]
        @test σ[2, 2] ≈ _lte_ec.λ * ε[1, 1]
        @test σ[3, 3] ≈ _lte_ec.λ * ε[1, 1]
    end
end

# η = −∂ψ/∂θ = (c/θ₀)(θ − θ₀) − β tr ε and c_v = θ ∂η/∂θ = cθ/θ₀
function test_linear_thermoelastic_entropy_and_heat_capacity()
    model = LinearThermoelastic()
    props = _lte_props
    Z = zeros(0)
    for ε in _lte_εs, θ in _lte_θs
        η = entropy(model, props, Z, Z, 0.0, ε, θ)
        @test η ≈ _lte_η_modules(ε, θ)
        @test η ≈ (_lte_c / _lte_θ_0) * (θ - _lte_θ_0) - _lte_β * tr(ε)
        @test heat_capacity(model, props, Z, Z, 0.0, ε, θ) ≈ _lte_c * θ / _lte_θ_0
        @test heat_capacity(model, props, Z, Z, 0.0, ε, θ, _lte_∇θs[1]) ≈ _lte_c * θ / _lte_θ_0
    end
end

function test_linear_thermoelastic_heat_conduction()
    model = LinearThermoelastic()
    props = _lte_props
    Z = zeros(0)
    for ε in _lte_εs, θ in _lte_θs, ∇θ in _lte_∇θs
        q = heat_flux(model, props, Z, Z, 0.0, ε, θ, ∇θ)
        @test q ≈ -_lte_k * ∇θ
        @test q ≈ heat_flux(FouriersLaw(), [_lte_k], ε, θ, ∇θ)
        @test dissipation(model, props, Z, Z, 0.0, ε, θ, ∇θ) ≈ _lte_k * dot(∇θ, ∇θ) / θ^2
    end
end

function test_linear_thermoelastic()
    test_linear_thermoelastic_construction()
    test_linear_thermoelastic_props()
    test_linear_thermoelastic_free_energy_and_stress()
    test_linear_thermoelastic_thermal_strain()
    test_linear_thermoelastic_entropy_and_heat_capacity()
    test_linear_thermoelastic_heat_conduction()
end

@testset "LinearThermoelastic" test_linear_thermoelastic()
