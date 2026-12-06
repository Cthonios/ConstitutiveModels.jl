const _hc_θ_0, _hc_c = 300.0, 2.5
const _hc_inputs = Dict(
    "reference temperature"  => _hc_θ_0,
    "specific heat capacity" => _hc_c
)
const _hc_∇us = (
    zero(Tensor{2, 3, Float64, 9}),
    Tensor{2, 3, Float64, 9}((0.1, -0.2, 0.05, 0.3, 0.2, -0.1, 0.0, 0.15, -0.05))
)
const _hc_θs = (250.0, _hc_θ_0, 310.0, 600.0)

function test_simple_heat_capacity_props()
    model = CM.SimpleHeatCapacity()
    props = initialize_props(model, _hc_inputs)
    @test props ≈ [_hc_θ_0, _hc_c]
    @test 2 == num_properties(model)
    @test 0 == num_state_variables(model)
    @test ["reference temperature", "specific heat capacity"] == property_names(model)
    @test length(property_names(model)) == num_properties(model)
end

# ψ = −(c/2θ₀)(θ − θ₀)², η = −∂ψ/∂θ, c_v = θ ∂η/∂θ = −θ ∂²ψ/∂θ²
function test_simple_heat_capacity_free_energy()
    model = CM.SimpleHeatCapacity()
    props = initialize_props(model, _hc_inputs)
    for ∇u in _hc_∇us
        @test helmholtz_free_energy(model, props, ∇u, _hc_θ_0) == 0.0
        for θ in _hc_θs
            ψ = helmholtz_free_energy(model, props, ∇u, θ)
            @test ψ ≈ -(_hc_c / (2 * _hc_θ_0)) * (θ - _hc_θ_0)^2
            @test ψ <= 0.0
            @test ψ == helmholtz_free_energy(model, props, _hc_∇us[1], θ)
        end
    end
end

function test_simple_heat_capacity_heat_capacity()
    model = CM.SimpleHeatCapacity()
    props = initialize_props(model, _hc_inputs)
    @test heat_capacity(model, props, _hc_∇us[1], _hc_θ_0) ≈ _hc_c
    for ∇u in _hc_∇us, θ in _hc_θs
        c_v = heat_capacity(model, props, ∇u, θ)
        ψ_θθ = Tensors.gradient(t -> Tensors.gradient(s -> helmholtz_free_energy(model, props, ∇u, s), t), θ)
        @test c_v ≈ _hc_c * θ / _hc_θ_0
        @test c_v ≈ -θ * ψ_θθ
        @test c_v > 0.0
    end
end

function test_simple_heat_capacity_entropy()
    model = CM.SimpleHeatCapacity()
    props = initialize_props(model, _hc_inputs)
    @test entropy(model, props, _hc_∇us[1], _hc_θ_0) == 0.0
    for ∇u in _hc_∇us, θ in _hc_θs
        η = entropy(model, props, ∇u, θ)
        @test η ≈ (_hc_c / _hc_θ_0) * (θ - _hc_θ_0)
        @test η ≈ -Tensors.gradient(s -> helmholtz_free_energy(model, props, ∇u, s), θ)
        @test heat_capacity(model, props, ∇u, θ) ≈ θ * Tensors.gradient(s -> entropy(model, props, ∇u, s), θ)
    end
end

function test_simple_heat_capacity_dissipation()
    model = CM.SimpleHeatCapacity()
    props = initialize_props(model, _hc_inputs)
    for ∇u in _hc_∇us, θ in _hc_θs
        @test dissipation(model, props, ∇u, θ) === 0.0
    end
end

function test_heat_capacity()
    test_simple_heat_capacity_props()
    test_simple_heat_capacity_free_energy()
    test_simple_heat_capacity_heat_capacity()
    test_simple_heat_capacity_entropy()
    test_simple_heat_capacity_dissipation()
end

test_heat_capacity()
