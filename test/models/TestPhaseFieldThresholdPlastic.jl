# ports of OptimiSM's test_PhaseFieldThresholdPlastic
function phase_field_threshold_plastic_helper(; residual_stiffness = nothing, Gc = 40.)
    model = PhaseFieldThresholdPlastic()
    E = 100.
    inputs = Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => E,
        "Poisson's ratio"              => 0.321,
        "critical energy release rate" => Gc,
        "regularization length"        => 1.,
        "yield stress"                 => 0.3 * E,
        "hardening modulus"            => 1.e-2 * E
    )
    if residual_stiffness !== nothing
        inputs["residual stiffness"] = residual_stiffness
    end
    return model, initialize_props(model, inputs)
end

function test_phase_field_threshold_plastic_zero_point()
    model, props = phase_field_threshold_plastic_helper()
    Z = initialize_state(model)
    Z_new = copy(Z)
    ∇u = zero(Tensor{2, 3, Float64, 9})
    ∇d = zero(Vec{3, Float64})
    @test helmholtz_free_energy(model, props, Z, Z_new, 0., ∇u, 0., 0., ∇d) ≈ 0. atol = 1e-12
    P, f, q = phase_field_gradients(model, props, Z, Z_new, 0., ∇u, 0., 0., ∇d)
    @test norm(P) ≈ 0. atol = 1e-12
    @test f ≈ 3 / 8 * props[4] / props[5]
    @test norm(q) ≈ 0. atol = 1e-12
    @test all(Z_new .== 0)
end

function test_phase_field_threshold_plastic_rotation_invariance()
    model, props = phase_field_threshold_plastic_helper()
    Z = initialize_state(model)
    Z_new = copy(Z)
    ∇u = Tensor{2, 3, Float64, 9}((0.9, 0.3, -0.6, 0.15, 0.6, 0.3, -0.3, 0.45, 0.75))
    d, ∇d = 0.4, Vec{3, Float64}((0.3, -0.2, 0.7))
    θ = 0.7
    Q = Tensor{2, 3, Float64, 9}((cos(θ), sin(θ), 0., -sin(θ), cos(θ), 0., 0., 0., 1.))
    ψ = helmholtz_free_energy(model, props, Z, Z_new, 0., ∇u, 0., d, ∇d)
    @test Z_new[7] > 0
    ψ_star = helmholtz_free_energy(model, props, Z, Z_new, 0., Q ⋅ ∇u ⋅ Q', 0., d, Q ⋅ ∇d)
    @test ψ ≈ ψ_star rtol = 1e-12
end

function test_phase_field_threshold_plastic_elastic_energy()
    model, props = phase_field_threshold_plastic_helper()
    Z = initialize_state(model)
    Z_new = copy(Z)
    E, ν, Y0 = 100., 0.321, props[7]
    ε = 0.5 * Y0 / E
    ∇u = Tensor{2, 3, Float64, 9}((ε, 0., 0., 0., -ν * ε, 0., 0., 0., -ν * ε))
    ∇d = zero(Vec{3, Float64})
    ψ = helmholtz_free_energy(model, props, Z, Z_new, 0., ∇u, 0., 0., ∇d)
    @test ψ ≈ E * ε^2 / 2 rtol = 1e-12
    σ = pk1_stress(model, props, Z, Z_new, 0., ∇u, 0., 0., ∇d)
    @test σ[1, 1] ≈ E * ε rtol = 1e-12
    @test norm(σ - σ[1, 1] * Vec{3, Float64}((1., 0., 0.)) ⊗ Vec{3, Float64}((1., 0., 0.))) ≈ 0. atol = 1e-10
    @test all(Z_new .== 0)
end

# monotonic uniaxial strain, with OptimiSM's closed form solutions
function test_phase_field_threshold_plastic_uniaxial_strain_path()
    model, props = phase_field_threshold_plastic_helper()
    κ, μ, Y0, H = props[2], props[3], props[7], props[8]
    λ = κ - 2 * μ / 3
    Z_old = initialize_state(model)
    Z_new = copy(Z_old)
    ∇d = zero(Vec{3, Float64})
    σ = zero(Tensor{2, 3, Float64, 9})
    for ε in 0.:0.1:0.9
        ∇u = Tensor{2, 3, Float64, 9}((ε, 0., 0., 0., 0., 0., 0., 0., 0.))
        σ = pk1_stress(model, props, Z_old, Z_new, 0., ∇u, 0., 0., ∇d)
        @test Z_new[7] ≈ max(0., (2 * ε * μ - Y0) / (3 * μ + H)) atol = 1e-12
        Z_old = copy(Z_new)
    end
    ε = 0.9
    σ_exact = (2 * μ * Y0 + 2 * ε * μ^2 + ε * H * λ + 2 * ε * H * μ + 3 * ε * λ * μ) / (3 * μ + H)
    @test σ[1, 1] ≈ σ_exact rtol = 1e-11
    # the plastic strain is deviatoric
    @test Z_old[1] + Z_old[4] + Z_old[6] ≈ 0. atol = 1e-12
end

# the degraded trial stress decides yield
function test_phase_field_threshold_plastic_damaged_yield()
    model, props = phase_field_threshold_plastic_helper()
    Z = initialize_state(model)
    Z_new = copy(Z)
    μ, Y0 = props[3], props[7]
    ε = 0.8 * Y0 / (2 * μ)
    ∇u = Tensor{2, 3, Float64, 9}((ε, 0., 0., 0., 0., 0., 0., 0., 0.))
    ∇d = zero(Vec{3, Float64})
    pk1_stress(model, props, Z, Z_new, 0., ∇u, 0., 0., ∇d)
    @test Z_new[7] == 0.
    pk1_stress(model, props, Z, Z_new, 0., 1.5 * ∇u, 0., 0., ∇d)
    @test Z_new[7] > 0.
    pk1_stress(model, props, Z, Z_new, 0., 1.5 * ∇u, 0., 0.5, ∇d)
    @test Z_new[7] == 0.
end

# analytic derivatives agree with the AD fallbacks and finite differences,
# on the elastic and plastic branches and from a plastically deformed state
function test_phase_field_threshold_plastic_derivatives(∇u, k)
    model, props = phase_field_threshold_plastic_helper(; residual_stiffness = k)
    Z_old = initialize_state(model)
    Z_old[1:7] .= (0.01, 0.002, 0., -0.004, 0.001, -0.006, 0.02)
    Z_new = copy(Z_old)
    d, ∇d = 0.3, Vec{3, Float64}((0.2, -0.1, 0.05))
    args = (model, props, Z_old, Z_new, 0., ∇u, 0., d, ∇d)
    sig = Tuple{CM.AbstractPhaseFieldModel, ntuple(_ -> Any, 8)...}
    P, f, q = phase_field_gradients(args...)
    P_ad, f_ad, q_ad = invoke(phase_field_gradients, sig, args...)
    @test P ≈ P_ad
    @test f ≈ f_ad
    @test q ≈ q_ad
    @test P ≈ Tensors.gradient(
        z -> helmholtz_free_energy(model, props, Z_old, Z_new, 0., z, 0., d, ∇d), ∇u
    )
    A, B, c, h, G = phase_field_hessians(args...)
    _, B_ad, c_ad, h_ad, G_ad = invoke(phase_field_hessians, sig, args...)
    A_ad = invoke(
        material_tangent,
        Tuple{CM.AbstractHyperelasticModel, ntuple(_ -> Any, 6)..., Vararg{Any}},
        args...
    )
    @test A ≈ A_ad
    @test B ≈ B_ad
    @test c ≈ c_ad
    @test h ≈ h_ad atol = 1e-14
    @test G ≈ G_ad

    grads(x, y) = phase_field_gradients(model, props, Z_old, Z_new, 0., x, 0., y, ∇d)
    ϵ = 1e-6
    Pp, fp, _ = grads(∇u, d + ϵ)
    Pm, fm, _ = grads(∇u, d - ϵ)
    @test norm(B - (Pp - Pm) / (2ϵ)) < 1e-6 * norm(B)
    @test c ≈ (fp - fm) / (2ϵ) rtol = 1e-6
    for m in 1:9
        δ = Tensor{2, 3, Float64, 9}(ntuple(i -> i == m ? ϵ : 0., 9))
        Pp, _, _ = grads(∇u + δ, d)
        Pm, _, _ = grads(∇u - δ, d)
        @test norm((Pp - Pm) / (2ϵ) - A ⊡ (δ / ϵ)) < 1e-6 * norm(A)
    end
    return Z_new[7] > Z_old[7]
end

@testset "PhaseFieldThresholdPlastic" begin
    test_phase_field_threshold_plastic_zero_point()
    test_phase_field_threshold_plastic_rotation_invariance()
    test_phase_field_threshold_plastic_elastic_energy()
    test_phase_field_threshold_plastic_uniaxial_strain_path()
    test_phase_field_threshold_plastic_damaged_yield()
    ∇u_elastic = Tensor{2, 3, Float64, 9}((0.05, 0.02, 0., -0.03, 0.04, 0., 0., 0., 0.))
    ∇u_plastic = Tensor{2, 3, Float64, 9}((1.2, 0.4, 0.2, -0.2, -0.6, 0., 0.1, 0., 0.2))
    ∇u_compressed = Tensor{2, 3, Float64, 9}((-1.2, 0.4, 0.2, -0.2, -0.6, 0., 0.1, 0., -0.2))
    for k in (nothing, 1e-3)
        @test !test_phase_field_threshold_plastic_derivatives(∇u_elastic, k)
        @test test_phase_field_threshold_plastic_derivatives(∇u_plastic, k)
        @test test_phase_field_threshold_plastic_derivatives(∇u_compressed, k)
    end
    model, _ = phase_field_threshold_plastic_helper()
    @test num_properties(model) == 8
    @test num_state_variables(model) == 7
    @test length(property_names(model)) == 8
    @test length(state_variable_names(model)) == 7
end
