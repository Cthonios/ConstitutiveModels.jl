function test_isotropic_linear_thermal_expansion()
    model = LinearThermalExpansion(Isotropy{2}())
    props = Dict(
        "bulk modulus"                     => 1e6,
        "coefficient of thermal expansion" => 1e-3,
        "reference temperature"            => 30.0,
        "shear modulus"                    => 1e6 # just need a dummy value
    )
    props = initialize_props(model, props)
    @test all(props .≈ [30.0, -3e3])
    motion = UniaxialStrain(t -> 1 + t)
    ε = linear_strain(motion, 0.5)
    θ = 60.0
    trε = tr(ε)
    ψ = -3e3 * (θ - 30.0) * trε
    σ = -3e3 * (θ - 30.0) * one(typeof(ε))
    η = 3e3 * trε
    @test 2 == num_properties(model)
    @test 0 == num_state_variables(model)
    @test ψ ≈ helmholtz_free_energy(model, props, ε, θ)
    @test σ ≈ cauchy_stress(model, props, ε, θ)
    @test η ≈ entropy(model, props, ε, θ)
end

const _te_inputs = Dict(
    "Young's modulus"                  => 200e3,
    "Poisson's ratio"                  => 0.3,
    "coefficient of thermal expansion" => 1.2e-5,
    "reference temperature"            => 293.0
)
const _te_εs = (
    zero(SymmetricTensor{2, 3, Float64, 6}),
    SymmetricTensor{2, 3, Float64, 6}((1e-3, -2e-3, 5e-4, 3e-3, 0.0, -1e-3)),
    SymmetricTensor{2, 3, Float64, 6}((2e-3, 0.0, 0.0, 2e-3, 0.0, 2e-3))
)
const _te_θs = (250.0, 293.0, 400.0)

function test_isotropic_linear_thermal_expansion_props()
    model = LinearThermalExpansion(Isotropy{2}())
    props = initialize_props(model, _te_inputs)
    κ = ElasticConstants(_te_inputs).κ
    @test props ≈ [293.0, -3 * κ * 1.2e-5]
    @test ["reference temperature", "β"] == property_names(model)
    @test length(property_names(model)) == num_properties(model)

    bad = LinearThermalExpansion(MyBadSymmetry{2}())
    @test_throws AssertionError initialize_props(bad, _te_inputs)
    @test_throws AssertionError property_names(bad)
end

# ψ = (θ − θ₀) M:ε, σ = ∂ψ/∂ε, η = −∂ψ/∂θ
function test_isotropic_linear_thermal_expansion_derivatives()
    model = LinearThermalExpansion(Isotropy{2}())
    props = initialize_props(model, _te_inputs)
    θ_0, β = props
    for ε in _te_εs, θ in _te_θs
        ψ = helmholtz_free_energy(model, props, ε, θ)
        σ = cauchy_stress(model, props, ε, θ)
        @test ψ ≈ β * (θ - θ_0) * tr(ε)
        @test σ ≈ β * (θ - θ_0) * one(ε)
        @test σ ≈ Tensors.gradient(e -> helmholtz_free_energy(model, props, e, θ), ε)
        @test σ == cauchy_stress(model, props, _te_εs[1], θ)

        η = entropy(model, props, ε, θ)
        @test η ≈ -β * tr(ε)
        @test η ≈ -Tensors.gradient(t -> helmholtz_free_energy(model, props, ε, t), θ)
        @test η == entropy(model, props, ε, θ_0)
    end
    @test helmholtz_free_energy(model, props, _te_εs[2], θ_0) == 0.0
    @test cauchy_stress(model, props, _te_εs[2], θ_0) == zero(SymmetricTensor{2, 3, Float64, 6})
end

# with linear elasticity, the free thermal strain ε = α(θ − θ₀)I is stress free
# and heating under full constraint gives σ = −3κα(θ − θ₀)I
function test_isotropic_linear_thermal_expansion_with_elasticity()
    model = LinearThermalExpansion(Isotropy{2}())
    props = initialize_props(model, _te_inputs)
    elastic = LinearElasticity()
    props_el = initialize_props(elastic, _te_inputs)
    α, θ_0 = 1.2e-5, props[1]
    κ = ElasticConstants(_te_inputs).κ
    σ_total(ε, θ) = cauchy_stress(elastic, props_el, ε, θ) + cauchy_stress(model, props, ε, θ)
    for θ in _te_θs
        ε_free = α * (θ - θ_0) * one(SymmetricTensor{2, 3, Float64, 6})
        @test norm(σ_total(ε_free, θ)) <= 1e-8 * κ * α * max(abs(θ - θ_0), 1.0)
        @test σ_total(zero(ε_free), θ) ≈ -3κ * α * (θ - θ_0) * one(ε_free)
    end
end

function test_thermal_expansion()
    test_isotropic_linear_thermal_expansion()
    test_isotropic_linear_thermal_expansion_props()
    test_isotropic_linear_thermal_expansion_derivatives()
    test_isotropic_linear_thermal_expansion_with_elasticity()
end

test_thermal_expansion()
