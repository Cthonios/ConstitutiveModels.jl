const _th_inputs = Dict(
    "density"                => 7.8,
    "reference temperature"  => 300.0,
    "specific heat capacity" => 2.5,
    "thermal conductivity"   => 4.0
)
const _th_∇us = (
    zero(Tensor{2, 3, Float64, 9}),
    Tensor{2, 3, Float64, 9}((0.2, -0.1, 0.3, 0.05, 0.4, -0.2, 0.1, 0.15, -0.3))
)
const _th_∇θs = (Vec{3, Float64}((1.0, 2.0, 3.0)), Vec{3, Float64}((-4.0, 0.5, 0.0)))
const _th_θs = (250.0, 300.0, 410.0)

_thermal_model() = Thermal(CM.SimpleHeatCapacity(), FouriersLaw())

function test_thermal_props()
    model = _thermal_model()
    props = initialize_props(model, _th_inputs)
    @test props ≈ [7.8, 300.0, 2.5, 4.0]
    @test 4 == num_properties(model)
    @test 0 == num_state_variables(model)
    @test isempty(initialize_state(model))
    @test ["density", "reference temperature", "specific heat capacity", "thermal conductivity"] ==
        property_names(model)
end

# every method must agree with the module it forwards to, given that module's props
function test_thermal_matches_modules()
    model = _thermal_model()
    props = initialize_props(model, _th_inputs)
    props_c, props_k = props[2:3], props[4:4]
    Z = zeros(0)
    for ∇u in _th_∇us, θ in _th_θs
        @test CM.density(model, props, Z, Z, 0.0, ∇u, θ) == 7.8
        @test helmholtz_free_energy(model, props, Z, Z, 0.0, ∇u, θ) ≈
            helmholtz_free_energy(CM.SimpleHeatCapacity(), props_c, ∇u, θ)
        @test entropy(model, props, Z, Z, 0.0, ∇u, θ) ≈
            entropy(CM.SimpleHeatCapacity(), props_c, ∇u, θ)
        @test heat_capacity(model, props, Z, Z, 0.0, ∇u, θ) ≈
            heat_capacity(CM.SimpleHeatCapacity(), props_c, ∇u, θ)
        for ∇θ in _th_∇θs
            @test heat_flux(model, props, Z, Z, 0.0, ∇u, θ, ∇θ) ≈
                heat_flux(FouriersLaw(), props_k, ∇u, θ, ∇θ)
            @test dissipation(model, props, Z, Z, 0.0, ∇u, θ, ∇θ) ≈
                dissipation(FouriersLaw(), props_k, ∇u, θ, ∇θ)
        end
    end
end

# η = −∂ψ/∂θ, c_v = θ ∂η/∂θ, a purely thermal model carries no stress,
# and the referential flux obeys Q = −kJC⁻¹∇θ with D ≥ 0
function test_thermal_thermodynamics()
    model = _thermal_model()
    props = initialize_props(model, _th_inputs)
    _, θ_0, c, k = props
    Z = zeros(0)
    for ∇u in _th_∇us, θ in _th_θs
        ψ(t) = helmholtz_free_energy(model, props, Z, Z, 0.0, ∇u, t)
        η = entropy(model, props, Z, Z, 0.0, ∇u, θ)
        @test ψ(θ) ≈ -(c / (2θ_0)) * (θ - θ_0)^2
        @test η ≈ -Tensors.gradient(ψ, θ)
        @test θ * Tensors.gradient(t -> entropy(model, props, Z, Z, 0.0, ∇u, t), θ) ≈ c * θ / θ_0
        @test pk1_stress(model, props, Z, Z, 0.0, ∇u, θ) == zero(∇u)

        F = ∇u + one(∇u)
        for ∇θ in _th_∇θs
            Q = heat_flux(model, props, Z, Z, 0.0, ∇u, θ, ∇θ)
            @test Q ≈ -k * det(F) * (inv(tdot(F)) ⋅ ∇θ)
            @test dissipation(model, props, Z, Z, 0.0, ∇u, θ, ∇θ) >= 0.0
        end
    end
end

function test_thermal()
    test_thermal_props()
    test_thermal_matches_modules()
    test_thermal_thermodynamics()
end

@testset "Thermal" test_thermal()
