# ports of OptimiSM's test_PhaseFieldThreshold
function phase_field_threshold_helper(; finite_deformations = true, residual_stiffness = nothing)
    model = PhaseFieldThreshold(; finite_deformations = finite_deformations)
    inputs = Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => 100.,
        "Poisson's ratio"              => 0.321,
        "critical energy release rate" => 40.,
        "regularization length"        => 1.
    )
    if residual_stiffness !== nothing
        inputs["residual stiffness"] = residual_stiffness
    end
    return model, initialize_props(model, inputs)
end

function test_phase_field_threshold_zero_point(finite_deformations)
    model, props = phase_field_threshold_helper(; finite_deformations = finite_deformations)
    Z = initialize_state(model)
    ∇u = zero(Tensor{2, 3, Float64, 9})
    ∇d = zero(Vec{3, Float64})
    Gc, l = props[4], props[5]
    @test helmholtz_free_energy(model, props, Z, Z, 0., ∇u, 0., 0., ∇d) ≈ 0. atol = 1e-12
    P, f, q = phase_field_gradients(model, props, Z, Z, 0., ∇u, 0., 0., ∇d)
    @test norm(P) ≈ 0. atol = 1e-12
    @test f ≈ 3 / 8 * Gc / l
    @test norm(q) ≈ 0. atol = 1e-12
end

function test_phase_field_threshold_rotation_invariance()
    model, props = phase_field_threshold_helper()
    Z = initialize_state(model)
    ∇u = Tensor{2, 3, Float64, 9}((0.3, 0.1, -0.2, 0.05, 0.2, 0.1, -0.1, 0.15, 0.25))
    d, ∇d = 0.4, Vec{3, Float64}((0.3, -0.2, 0.7))
    θ = 0.7
    Q = Tensor{2, 3, Float64, 9}((cos(θ), sin(θ), 0., -sin(θ), cos(θ), 0., 0., 0., 1.))
    ∇u_star = Q ⋅ (∇u + one(∇u)) - one(∇u)
    ψ = helmholtz_free_energy(model, props, Z, Z, 0., ∇u, 0., d, ∇d)
    ψ_star = helmholtz_free_energy(model, props, Z, Z, 0., ∇u_star, 0., d, Q ⋅ ∇d)
    @test ψ ≈ ψ_star rtol = 1e-12
end

function test_phase_field_threshold_uniaxial()
    model, props = phase_field_threshold_helper()
    Z = initialize_state(model)
    E, ν = 100., 0.321
    ε = 0.1
    F = Tensor{2, 3, Float64, 9}((exp(ε), 0., 0., 0., exp(-ν * ε), 0., 0., 0., exp(-ν * ε)))
    ∇u = F - one(F)
    d, ∇d = 0.15, zero(Vec{3, Float64})
    Gc, l = props[4], props[5]
    g = (1 - d)^2
    ψ = helmholtz_free_energy(model, props, Z, Z, 0., ∇u, 0., d, ∇d)
    @test ψ ≈ g * E * ε^2 / 2 + 3 / 8 * Gc / l * d rtol = 1e-12
    P = pk1_stress(model, props, Z, Z, 0., ∇u, 0., d, ∇d)
    τ = P ⋅ F'
    @test τ[1, 1] ≈ g * E * ε rtol = 1e-12
    for (i, j) in ((2, 2), (3, 3), (1, 2), (2, 3), (1, 3))
        @test τ[i, j] ≈ 0. atol = 1e-12
    end
end

# compression is not degraded
function test_phase_field_threshold_compression(finite_deformations)
    model, props = phase_field_threshold_helper(; finite_deformations = finite_deformations)
    Z = initialize_state(model)
    ∇u = -0.01 * one(Tensor{2, 3, Float64, 9})
    ∇d = zero(Vec{3, Float64})
    ψ0 = strain_energy_density(model, props, ∇u, 0.)
    @test strain_energy_density(model, props, ∇u, 0.9) ≈ ψ0
    @test phase_potential_density(model, props, 0.5, ∇d) ≈ 3 / 8 * props[4] / props[5] * 0.5
end

# second derivatives agree with finite differences of the first
function test_phase_field_threshold_hessians(finite_deformations, k)
    model, props = phase_field_threshold_helper(; finite_deformations = finite_deformations, residual_stiffness = k)
    Z = initialize_state(model)
    ∇u = Tensor{2, 3, Float64, 9}((0.05, 0.02, 0., -0.03, 0.04, 0., 0., 0., 0.))
    d, ∇d = 0.3, Vec{3, Float64}((0.2, -0.1, 0.))
    grads(x, y, z) = phase_field_gradients(model, props, Z, Z, 0., x, 0., y, z)
    A, B, c, h, G = phase_field_hessians(model, props, Z, Z, 0., ∇u, 0., d, ∇d)
    ϵ = 1e-6
    Pp, fp, qp = grads(∇u, d + ϵ, ∇d)
    Pm, fm, qm = grads(∇u, d - ϵ, ∇d)
    @test norm(B - (Pp - Pm) / (2ϵ)) < 1e-6 * norm(B)
    @test c ≈ (fp - fm) / (2ϵ) rtol = 1e-6
    @test norm(h) ≈ 0. atol = 1e-12
    @test G ≈ 3 / 4 * props[4] * props[5] * one(G)
    for k in 1:9
        δ = Tensor{2, 3, Float64, 9}(ntuple(i -> i == k ? ϵ : 0., 9))
        Pp, _, _ = grads(∇u + δ, d, ∇d)
        Pm, _, _ = grads(∇u - δ, d, ∇d)
        @test norm((Pp - Pm) / (2ϵ) - A ⊡ (δ / ϵ)) < 1e-6 * norm(A)
    end
end

# analytic derivatives agree with the AD fallbacks of AbstractPhaseFieldModel
function test_phase_field_threshold_ad_fallback(finite_deformations, ∇u, k)
    model, props = phase_field_threshold_helper(; finite_deformations = finite_deformations, residual_stiffness = k)
    Z = initialize_state(model)
    d, ∇d = 0.3, Vec{3, Float64}((0.2, -0.1, 0.05))
    args = (model, props, Z, Z, 0., ∇u, 0., d, ∇d)
    sig = Tuple{CM.AbstractPhaseFieldModel, ntuple(_ -> Any, 8)...}
    P, f, q = phase_field_gradients(args...)
    P_ad, f_ad, q_ad = invoke(phase_field_gradients, sig, args...)
    @test P ≈ P_ad
    @test f ≈ f_ad
    @test q ≈ q_ad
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
    @test P_ad ≈ Tensors.gradient(
        z -> helmholtz_free_energy(model, props, Z, Z, 0., z, 0., d, ∇d), ∇u
    )
end

# the residual stiffness k is optional, and fully damaged material keeps the
# fraction k of its tensile energy and stiffness
function test_phase_field_threshold_residual_stiffness(finite_deformations)
    model, props0 = phase_field_threshold_helper(; finite_deformations = finite_deformations)
    @test props0[6] == 0.
    k = 1e-3
    _, props = phase_field_threshold_helper(; finite_deformations = finite_deformations, residual_stiffness = k)
    @test props[6] == k
    Z = initialize_state(model)
    ∇u = Tensor{2, 3, Float64, 9}((0.05, 0.02, 0., -0.03, 0.04, 0., 0., 0., 0.))
    ∇d = zero(Vec{3, Float64})
    ψ0 = strain_energy_density(model, props, ∇u, 0.)
    @test ψ0 ≈ strain_energy_density(model, props0, ∇u, 0.)
    @test strain_energy_density(model, props0, ∇u, 1.) ≈ 0. atol = 1e-14
    @test strain_energy_density(model, props, ∇u, 1.) ≈ k * ψ0
    A0 = material_tangent(model, props, Z, Z, 0., ∇u, 0., 0., ∇d)
    A1 = material_tangent(model, props, Z, Z, 0., ∇u, 0., 1., ∇d)
    A1_0 = material_tangent(model, props0, Z, Z, 0., ∇u, 0., 1., ∇d)
    @test norm(A1) > 0.5 * k * norm(A0)
    @test norm(A1) > norm(A1_0)
end

@testset "PhaseFieldThreshold" begin
    for finite_deformations in (true, false)
        # expansion and compression branches of the volumetric split
        for ∇u in (
            Tensor{2, 3, Float64, 9}((0.05, 0.02, 0., -0.03, 0.04, 0., 0., 0., 0.)),
            Tensor{2, 3, Float64, 9}((-0.05, 0.02, 0.01, -0.03, -0.04, 0., 0.02, 0., 0.01))
        )
            for k in (nothing, 1e-3)
                test_phase_field_threshold_ad_fallback(finite_deformations, ∇u, k)
            end
        end
        test_phase_field_threshold_residual_stiffness(finite_deformations)
        test_phase_field_threshold_zero_point(finite_deformations)
        test_phase_field_threshold_compression(finite_deformations)
        test_phase_field_threshold_hessians(finite_deformations, nothing)
        test_phase_field_threshold_hessians(finite_deformations, 1e-3)
    end
    test_phase_field_threshold_rotation_invariance()
    test_phase_field_threshold_uniaxial()
    model, _ = phase_field_threshold_helper()
    @test num_properties(model) == 6
    @test num_state_variables(model) == 0
    @test length(property_names(model)) == 6
end
