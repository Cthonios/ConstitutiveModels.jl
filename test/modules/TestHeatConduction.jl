struct MyHeatConduction <: CM.AbstractHeatConduction
end

function test_bad_heat_conduction_interface()
    model = MyHeatConduction()
    props = Float64[]
    ∇u = zero(Tensor{2, 3, Float64, 9})
    θ = 30.0
    ∇θ = Vec{3, Float64}((1.0, 2.0, 3.0))
    @test_throws CM.UnImplementedMethodError dissipation(model, props, ∇u, θ, ∇θ)
    @test_throws CM.UnImplementedMethodError heat_flux(model, props, ∇u, θ, ∇θ)
end

function test_bad_fouriers_law_symmetry()
    model = FouriersLaw(MyBadSymmetry{2}())
    props = Dict(
        "thermal conductivity" => 1e-4
    )
    @test_throws AssertionError initialize_props(model, props)
end

function test_isotropic_fouriers_law_no_deformation()
    model = FouriersLaw(Isotropy{2}())
    props = Dict(
        "thermal conductivity" => 1e-4
    )
    props = initialize_props(model, props)
    @test 1 == num_properties(model)
    @test 0 == num_state_variables(model)
    @test all([1e-4] ≈ props)

    # non-linear case
    ∇u = zero(Tensor{2, 3, Float64, 9})
    θ = 30.0
    ∇θ = Vec{3, Float64}((1.0, 2.0, 3.0))
    d = dissipation(model, props, ∇u, θ, ∇θ)
    q = heat_flux(model, props, ∇u, θ, ∇θ)
    # @show d
    # @show 
    @test d ≈ 1e-4 / 900 * dot(∇θ, ∇θ)
    @test q ≈ -1e-4 * ∇θ

end

const _hf_k = 2.5
const _hf_∇θs = (
    Vec{3, Float64}((1.0, 2.0, 3.0)),
    Vec{3, Float64}((-4.0, 0.5, 0.0)),
    zero(Vec{3, Float64})
)
const _hf_θs = (250.0, 300.0, 600.0)

function test_isotropic_fouriers_law_props()
    model = FouriersLaw()
    @test model.symmetry isa Isotropy{2}
    @test ["thermal conductivity"] == property_names(model)
    @test_throws AssertionError property_names(FouriersLaw(MyBadSymmetry{2}()))
end

# q = −k∇θ = −∂χ/∂∇θ with χ = ½k|∇θ|², and D = −q⋅∇θ/θ² = k|∇θ|²/θ² ≥ 0
function test_isotropic_fouriers_law_linear_kinematics()
    model = FouriersLaw()
    props = [_hf_k]
    εs = (
        zero(SymmetricTensor{2, 3, Float64, 6}),
        SymmetricTensor{2, 3, Float64, 6}((0.01, -0.02, 0.005, 0.03, 0.0, -0.01))
    )
    for ε in εs, θ in _hf_θs, ∇θ in _hf_∇θs
        q = heat_flux(model, props, ε, θ, ∇θ)
        @test q ≈ -_hf_k * ∇θ
        @test q ≈ -Tensors.gradient(g -> 0.5 * _hf_k * dot(g, g), ∇θ)
        @test dot(q, ∇θ) <= 0.0
        @test q == heat_flux(model, props, εs[1], θ, ∇θ)

        d = dissipation(model, props, ε, θ, ∇θ)
        @test d ≈ _hf_k * dot(∇θ, ∇θ) / θ^2
        @test d >= 0.0
    end
    @test dissipation(model, props, εs[1], 300.0, _hf_∇θs[3]) == 0.0
end

# ∇θ is referential: Q = −k J C⁻¹ ∇θ, the spatial flux q = F Q / J obeys
# q = −k ∇ₓθ with ∇ₓθ = F⁻ᵀ∇θ, and D = −Q⋅∇θ/θ² ≥ 0 for any F
function test_isotropic_fouriers_law_finite_kinematics()
    model = FouriersLaw()
    props = [_hf_k]
    θ = 300.0
    I = one(Tensor{2, 3, Float64, 9})
    R = rotation_tensor(Vec{3, Float64}((0.0, 0.0, 1.0)), Float64(π))
    U = Tensor{2, 3, Float64, 9}((1.5, 0.0, 0.0, 0.0, 0.8, 0.0, 0.0, 0.0, 1.1))
    Fs = (
        U,
        Tensor{2, 3, Float64, 9}((1.0, 0.0, 0.0, 0.4, 1.0, 0.0, 0.0, 0.0, 1.0)),
        R,
        rotation_tensor(0.3, 1.1, -0.7) ⋅ U,
        I + Tensor{2, 3, Float64, 9}((0.2, -0.1, 0.3, 0.05, 0.4, -0.2, 0.1, 0.15, -0.3))
    )
    for F in Fs, ∇θ in _hf_∇θs
        ∇u = F - I
        J = det(F)
        Q = heat_flux(model, props, ∇u, θ, ∇θ)
        @test Q ≈ -_hf_k * J * (inv(tdot(F)) ⋅ ∇θ)
        @test F ⋅ Q / J ≈ -_hf_k * (inv(F)' ⋅ ∇θ)
        @test Q ≈ heat_flux(model, props, R ⋅ F - I, θ, ∇θ)

        d = dissipation(model, props, ∇u, θ, ∇θ)
        @test d ≈ -dot(Q, ∇θ) / θ^2
        @test d >= 0.0
    end

    # rigid motions leave the referential flux unchanged
    for ∇θ in _hf_∇θs
        @test heat_flux(model, props, R - I, θ, ∇θ) ≈ -_hf_k * ∇θ
        @test dissipation(model, props, R - I, θ, ∇θ) ≈ _hf_k * dot(∇θ, ∇θ) / θ^2
    end
end

function test_heat_conduction()
    test_bad_fouriers_law_symmetry()
    test_bad_heat_conduction_interface()
    test_isotropic_fouriers_law_no_deformation()
    test_isotropic_fouriers_law_props()
    test_isotropic_fouriers_law_linear_kinematics()
    test_isotropic_fouriers_law_finite_kinematics()
end

test_heat_conduction()
