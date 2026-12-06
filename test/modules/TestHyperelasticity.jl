function _test_ad_equal_analytic_for_hyper_material_tangent(
    model, props, Z_old, Z_new, Δt, ∇us, θ;
    atol = 1e-10, rtol = 1e-10
)
    As_ad = map(x -> Tensors.gradient(
        z -> pk1_stress(model, props, Z_old, Z_new, Δt, z, θ), x
    ), ∇us)
    As_an = material_tangent.((model,), (props,), (Z_old,), (Z_new,), (Δt,), ∇us, (θ,))
    # display(map((x, y) -> x - y, As_ad, As_an))
    @test all(map((x, y) -> isapprox(x, y, atol = atol, rtol = rtol), As_ad, As_an))
end

function _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, Z_old, Z_new, Δt, ∇us, θ)
    Ps_ad = map(x -> Tensors.gradient(
        z -> helmholtz_free_energy(model, props, Z_old, Z_new, Δt, z, θ), x
    ), ∇us)
    Ps_an = pk1_stress.((model,), (props,), (Z_old,), (Z_new,), (Δt,), ∇us, (θ,))
    # display(map((x, y) -> x - y, Ps_ad, Ps_an))
    # @assert false
    @test all(map((x, y) -> isapprox(x, y, atol = 1e-10, rtol = 1e-10), Ps_ad, Ps_an))
end

# Directional central differences along a fixed non-symmetric direction:
# pk1 stress against the energy and the material tangent against the pk1 stress
const _G_fd = Tensor{2, 3, Float64, 9}((0.2, -0.1, 0.3, 0.05, 0.4, -0.2, 0.1, 0.15, -0.3))

function _test_fd_equal_analytic_for_hyper(model, props, Z_old, Z_new, Δt, ∇us, θ; h = 1e-6, rtol = 1e-6)
    ψ = z -> helmholtz_free_energy(model, props, Z_old, Z_new, Δt, z, θ)
    P = z -> pk1_stress(model, props, Z_old, Z_new, Δt, z, θ)
    for ∇u in ∇us
        P_an = P(∇u)
        A_an = material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ)
        dψ_fd = (ψ(∇u + h * _G_fd) - ψ(∇u - h * _G_fd)) / (2h)
        dP_fd = (P(∇u + h * _G_fd) - P(∇u - h * _G_fd)) / (2h)
        @test abs(P_an ⊡ _G_fd - dψ_fd) <= rtol * (norm(P_an) + norm(A_an ⊡ _G_fd))
        @test norm(A_an ⊡ _G_fd - dP_fd) <= rtol * norm(A_an ⊡ _G_fd)
    end
end

#########################################################
# ArrudaBoyce
#########################################################
# ψ_dev(Ī₁) in closed form; ψ₁ = ∂ψ_dev/∂Ī₁ gives an effective modulus μ_e = 2ψ₁
function _arruda_boyce_ψ_dev(props, I_1_bar)
    μ, sqrt_n = props[3], props[4]
    λc = sqrt(I_1_bar / 3)
    β = CM.inverse_langevin_approximation(λc / sqrt_n, CM.TreloarApproximation())
    return μ * sqrt_n * (β * λc - sqrt_n * log(sinh(β) / β))
end

_arruda_boyce_μ_e(props, I_1_bar) = 2 * Tensors.gradient(x -> _arruda_boyce_ψ_dev(props, x), I_1_bar)

function test_arruda_boyce_pure_shear_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.00
        1.0, 1.25
    end
    motion = PureShearStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> λ_func(x.time), history)

    I_1_bars = λs.^2 .+ λs.^(-2) .+ 1
    μs = _arruda_boyce_μ_e.((props,), I_1_bars)

    ψs_an = _arruda_boyce_ψ_dev.((props,), I_1_bars)
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = (μs / 3) .* (0.5 * (λs.^2 .+ λs.^(-2)) .- 1)
    σ_yy_an = σ_xx_an
    σ_zz_an = (μs / 3) .* (2 .- λs.^2 .- λs.^(-2))
    σ_xy_an = (μs / 2) .* (λs.^2 .- λs.^(-2))
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_zz_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_arruda_boyce_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 1.00
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)

    I_1_bars = 3 .+ γs.^2
    μs = _arruda_boyce_μ_e.((props,), I_1_bars)

    ψs_an = _arruda_boyce_ψ_dev.((props,), I_1_bars)
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = (2. / 3.) * μs .* γs.^2
    σ_yy_an = -(1. / 3.) * μs .* γs.^2
    σ_xy_an = μs .* γs
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_arruda_boyce_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    κ = props[2]

    I_1_bars = λs.^(-2. / 3.) .* (λs.^2 .+ 2)
    μs = _arruda_boyce_μ_e.((props,), I_1_bars)

    ψs_an = 0.5 * κ * (0.5 * (λs .* λs .- 1) .- log.(λs)) .+ _arruda_boyce_ψ_dev.((props,), I_1_bars)
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = 0.5 * κ .* (λs .- 1. ./ λs) +
              (2. / 3.) * μs .* (λs.^2 .- 1.) .* λs .^ (-5. / 3.)
    σ_yy_an = 0.5 * κ .* (λs .- 1. ./ λs) -
              (1. / 3.) * μs .* (λs.^2 .- 1.) .* λs .^ (-5. / 3.)
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_arruda_boyce()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "n"               => 25.0
    )
    model = Hyperelastic(ArrudaBoyce())
    test_arruda_boyce_pure_shear_strain(model, inputs)
    test_arruda_boyce_simple_shear(model, inputs)
    test_arruda_boyce_uniaxial_strain(model, inputs)
end

#########################################################
# Gent
#########################################################
function test_gent_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.25
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)

    κ, μ, Jm = props[2], props[3], props[4]
    σ_xx_an = (2. / 3.) * Jm * μ * γs.^2 ./ (Jm .- γs.^2)
    σ_yy_an = -(1. / 3.) * Jm * μ * γs.^2 ./ (Jm .- γs.^2)
    σ_xy_an = Jm * μ * γs ./ (Jm .- γs.^2)
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_gent_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)

    κ, μ, Jm = props[2], props[3], props[4]
    σ_xx_an = 0.5 * κ .* (λs .- 1. ./ λs) -
              (2. / 3.) * Jm * μ .* (λs.^2 .- 1.) ./
              (λs.^3 - (Jm + 3) * λs.^(5. / 3.) + 2. * λs)
    σ_yy_an = 0.5 * κ .* (λs .- 1. ./ λs) +
              (1. / 3.) * Jm * μ .* (λs.^2 .- 1.) ./
              (λs.^3 - (Jm + 3) * λs.^(5. / 3.) + 2. * λs)
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an; rtol=1e-7)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_gent()
    inputs = Dict(
        "density"         => 1e3,
        "Young's modulus" => 1.0e6,
        "Poisson's ratio" => 0.3,
        "Jm"              => 13.125
    )
    model = Hyperelastic(Gent())
    test_gent_simple_shear(model, inputs)
    test_gent_uniaxial_strain(model, inputs)
end

#########################################################
# Hencky
#########################################################
# Closed forms with logarithmic principal strains εᵢ = ln λᵢ and J = λ₁λ₂λ₃:
#   ψ = ½κ(ln J)² + μ|dev ε|²,   σᵢ = [κ ln J + 2μ(εᵢ − ln J/3)] / J
function _hencky_principal(κ, μ, λ1, λ2, λ3)
    ε = Vec{3}((log(λ1), log(λ2), log(λ3)))
    lnJ = sum(ε)
    e = ε - (lnJ / 3) * Vec{3}((1., 1., 1.))
    ψ = 0.5κ * lnJ^2 + μ * (e ⋅ e)
    σ = (κ * lnJ * Vec{3}((1., 1., 1.)) + 2μ * e) / exp(lnJ)
    return ψ, σ
end

_hencky_energies(model, props, ∇us) =
    helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))

function _test_hencky_derivatives(model, props, ∇us)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_fd_equal_analytic_for_hyper(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

# Simple shear: V has principal stretches λ, 1/λ, 1 with λ = γ/2 + √(1 + γ²/4),
# rotated by 2θ with tan 2θ = 2/γ, so σ₃₃ = 0 and σ₂₂ = −σ₁₁
function test_hencky_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.0
        1.0, 1.0
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)
    κ, μ = props[2], props[3]

    λs = γs / 2 .+ sqrt.(1 .+ γs.^2 / 4)
    c2θ = γs ./ sqrt.(4 .+ γs.^2)
    s2θ = 2 ./ sqrt.(4 .+ γs.^2)

    @test all(_hencky_energies(model, props, ∇us) .≈ 2μ * log.(λs).^2)

    σ_xx_an = 2μ * log.(λs) .* c2θ
    σ_xy_an = 2μ * log.(λs) .* s2θ
    test_stress_eq(motion, σs, σ_xx_an, -σ_xx_an, zero(σ_xx_an), σ_xy_an; atol = 1e-8)

    _test_hencky_derivatives(model, props, ∇us)
end

# Pure shear strain: ln V = ln λ (e₁⊗e₂ + e₂⊗e₁) and J = 1
function test_hencky_pure_shear_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.0
        1.0, 1.5
    end
    motion = PureShearStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> λ_func(x.time), history)
    κ, μ = props[2], props[3]

    @test all(_hencky_energies(model, props, ∇us) .≈ 2μ * log.(λs).^2)

    zs = zero(λs)
    test_stress_eq(motion, σs, zs, zs, zs, 2μ * log.(λs); atol = 1e-8)

    _test_hencky_derivatives(model, props, ∇us)
end

function test_hencky_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.0
        0.5, 0.5
        1.0, 2.0
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    κ, μ = props[2], props[3]

    an = _hencky_principal.(κ, μ, λs, 1.0, 1.0)
    @test all(_hencky_energies(model, props, ∇us) .≈ first.(an))
    test_stress_eq(motion, σs, map(x -> x[2][1], an), map(x -> x[2][2], an); atol = 1e-8)

    _test_hencky_derivatives(model, props, ∇us)
end

function test_hencky_biaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    κ, μ = props[2], props[3]
    λ1_func = @piecewise_linear begin
        0.0, 1.0
        1.0, 1.3
    end
    λ2_func = @piecewise_linear begin
        0.0, 1.0
        1.0, 0.8
    end
    # equal stretches give a repeated in-plane eigenvalue
    for motion in (BiaxialStrain(λ1_func, λ2_func), BiaxialStrain(λ1_func, λ1_func))
        history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
        ∇us = map(x -> x.kinematics, history)
        σs = map(x -> x.material_output, history)

        for (∇u, σ) in zip(∇us, σs)
            ψ_an, σ_an = _hencky_principal(κ, μ, ∇u[1, 1] + 1, ∇u[2, 2] + 1, 1.0)
            @test helmholtz_free_energy(model, props, zeros(0), zeros(0), 0.0, ∇u, 0.0) ≈ ψ_an
            @test Vec{3}((σ[1, 1], σ[2, 2], σ[3, 3])) ≈ σ_an atol = 1e-8
            @test norm(σ - diagm(SymmetricTensor{2, 3}, σ_an)) < 1e-8
        end

        _test_hencky_derivatives(model, props, ∇us)
    end
end

# J = 1 with a repeated lateral stretch λ^(-1/2)
function test_hencky_isochoric_uniaxial_stress(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.0
        1.0, 2.0
    end
    motion = IsochoricUniaxialStress(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    κ, μ = props[2], props[3]

    for (∇u, σ) in zip(∇us, σs)
        λ = ∇u[1, 1] + 1
        ψ_an, σ_an = _hencky_principal(κ, μ, λ, 1 / sqrt(λ), 1 / sqrt(λ))
        @test helmholtz_free_energy(model, props, zeros(0), zeros(0), 0.0, ∇u, 0.0) ≈ ψ_an
        @test σ_an ≈ Vec{3}((2μ * log(λ), -μ * log(λ), -μ * log(λ)))
        @test norm(σ - diagm(SymmetricTensor{2, 3}, σ_an)) < 1e-8
    end

    _test_hencky_derivatives(model, props, ∇us)
end

# σ₂₂ = σ₃₃ = 0 is linear in the logarithmic strains, so the lateral stretch is
# exactly λ^(−ν) and σ₁₁ = E ln λ / J with J = λ^(1−2ν)
function test_hencky_uniaxial_stress(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.0
        1.0, 2.0
    end
    motion = UniaxialStressDisplacementControl(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    κ, μ = props[2], props[3]

    E = 9κ * μ / (3κ + μ)
    ν = (3κ - 2μ) / (2 * (3κ + μ))
    @test all(map(x -> x[2, 2] + 1.0, ∇us) .≈ λs.^(-ν))
    test_stress_eq(motion, σs, E * log.(λs) ./ λs.^(1 - 2ν), zero(λs); atol = 1e-7)

    _test_hencky_derivatives(model, props, ∇us)
end

function test_hencky()
    inputs = Dict(
        "density"         => 1e3,
        "Young's modulus" => 70.0e3,
        "Poisson's ratio" => 0.3
    )
    model = Hyperelastic(Hencky())
    test_hencky_simple_shear(model, inputs)
    test_hencky_pure_shear_strain(model, inputs)
    test_hencky_uniaxial_strain(model, inputs)
    test_hencky_biaxial_strain(model, inputs)
    test_hencky_isochoric_uniaxial_stress(model, inputs)
    test_hencky_uniaxial_stress(model, inputs)
end

#########################################################
# LinearElasticity
#########################################################
function test_linear_elastic_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.25
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)
    λ, μ = props[2], props[3]
    σ_xx_an = 0. * γs
    σ_yy_an = 0. * γs
    σ_xy_an = μ * γs
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_xy_an)
end

function test_linear_elastic_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    εs = λs .- 1.
    λ, μ = props[2], props[3]
    σ_xx_an = λ * εs .+ 2. * μ * εs
    σ_yy_an = λ * εs
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)
end

# TODO
function test_linear_elastic_uniaxial_stress(model, inputs)
    props = initialize_props(model, inputs)
    # λ_func = @piecewise_linear begin
    #     0.0, 0.25
    #     1.0, 4.00
    # end
    λ_func = t -> 1 + 3t
    motion = UniaxialStressDisplacementControl(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    εs = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λ, μ = props[2], props[3]
    E = μ * (3. * λ + 2. * μ) / (λ + μ)
    ν = λ / (2. * (λ + μ))
    ε_xx_an = map(x -> x[1, 1] / E, σs)
    ε_yy_an = -ν * ε_xx_an
    test_strain_eq(motion, εs, ε_xx_an, ε_yy_an)
end

const _∇u_linear_elastic = 1e-3 * Tensor{2, 3, Float64, 9}((0.2, -0.1, 0.3, 0.05, 0.4, -0.2, 0.1, 0.15, -0.3))

# ψ = ½ σ:ε (Clapeyron), σ = ∂ψ/∂ε, and only the symmetric part of ∇u contributes
function test_linear_elastic_energy(model, inputs)
    mod = model.model
    props = initialize_props(model, inputs)
    mod_props = initialize_props(mod, inputs)
    ∇u = _∇u_linear_elastic
    ε = symmetric(∇u)
    W = skew(∇u)

    ψ = helmholtz_free_energy(mod, mod_props, ∇u, 0.0)
    σ = cauchy_stress(mod, mod_props, ε, 0.0)
    @test ψ ≈ helmholtz_free_energy(mod, mod_props, ε, 0.0)
    @test ψ ≈ 0.5 * (σ ⊡ ε)
    @test helmholtz_free_energy(mod, mod_props, ∇u - W, 0.0) ≈ ψ
    @test helmholtz_free_energy(mod, mod_props, zero(∇u), 0.0) == 0.0
    @test ψ ≈ helmholtz_free_energy(model, props, zeros(0), zeros(0), 0.0, ∇u, 0.0)

    @test Tensors.gradient(e -> helmholtz_free_energy(mod, mod_props, e, 0.0), ε) ≈ σ
    @test Tensors.gradient(z -> helmholtz_free_energy(mod, mod_props, z, 0.0), ∇u) ≈ σ
end

# P = J σ F⁻ᵀ, which agrees with σ to first order in ∇u
function test_linear_elastic_pk1_stress(model, inputs)
    mod = model.model
    props = initialize_props(model, inputs)
    mod_props = initialize_props(mod, inputs)
    for ∇u in (_∇u_linear_elastic, 100 * _∇u_linear_elastic)
        F = ∇u + one(∇u)
        P = pk1_stress(mod, mod_props, ∇u, 0.0)
        σ = cauchy_stress(mod, mod_props, ∇u, 0.0)
        @test P ⋅ F' / det(F) ≈ σ
        @test P ≈ pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇u, 0.0)
    end
    @test pk1_stress(mod, mod_props, zero(_∇u_linear_elastic), 0.0) == zero(_∇u_linear_elastic)

    ∇u = _∇u_linear_elastic
    P = pk1_stress(mod, mod_props, ∇u, 0.0)
    σ = cauchy_stress(mod, mod_props, ∇u, 0.0)
    @test norm(P - σ) < 10 * norm(∇u) * norm(σ)
end

# ℂ = λ I⊗I + 2μ 𝕀 = ∂σ/∂ε = ∂²ψ/∂ε², independent of the strain
function test_linear_elastic_spatial_tangent(model, inputs)
    mod = model.model
    mod_props = initialize_props(mod, inputs)
    λ, μ = mod_props[1], mod_props[2]
    ∇u = _∇u_linear_elastic
    ε = symmetric(∇u)
    I = one(ε)

    ℂ = spatial_tangent(mod, mod_props, ε, 0.0)
    @test ℂ isa SymmetricTensor{4, 3}
    @test ℂ ≈ λ * I ⊗ I + 2μ * one(SymmetricTensor{4, 3})
    @test spatial_tangent(mod, mod_props, ∇u, 0.0) == ℂ
    @test spatial_tangent(mod, mod_props, zero(ε), 0.0) == ℂ
    @test ℂ ⊡ ε ≈ cauchy_stress(mod, mod_props, ε, 0.0)
    @test Tensors.gradient(e -> cauchy_stress(mod, mod_props, e, 0.0), ε) ≈ ℂ
    @test Tensors.hessian(e -> helmholtz_free_energy(mod, mod_props, e, 0.0), ε) ≈ ℂ
end

function test_linear_elastic_p_wave_modulus(model, inputs)
    mod = model.model
    props = initialize_props(model, inputs)
    mod_props = initialize_props(mod, inputs)
    E, ν = inputs["Young's modulus"], inputs["Poisson's ratio"]
    M = p_wave_modulus(mod, mod_props)
    @test M ≈ E * (1 - ν) / ((1 + ν) * (1 - 2ν))
    @test M ≈ spatial_tangent(mod, mod_props, zero(SymmetricTensor{2, 3, Float64, 6}), 0.0)[1, 1, 1, 1]
    @test p_wave_modulus(model, props) ≈ M
end

# Float32 in must give Float32 out; Float64 literals currently promote ψ, σ and P
function test_linear_elastic_precision_is_preserved(model, inputs)
    mod = model.model
    props = Vector{Float32}(initialize_props(mod, inputs))
    ∇u = Tensor{2, 3, Float32, 9}(Float32.(_∇u_linear_elastic.data))
    @test_broken eltype(helmholtz_free_energy(mod, props, ∇u, 0.0f0)) === Float32
    @test_broken eltype(cauchy_stress(mod, props, ∇u, 0.0f0)) === Float32
    @test_broken eltype(pk1_stress(mod, props, ∇u, 0.0f0)) === Float32
    @test eltype(spatial_tangent(mod, props, ∇u, 0.0f0)) === Float32
end

function test_linear_elastic()
    inputs = Dict(
        "density"         => 1e3,
        "Young's modulus" => 70.0e9,
        "Poisson's ratio" => 0.3
    )
    model = Hyperelastic(LinearElasticity())
    test_linear_elastic_simple_shear(model, inputs)
    test_linear_elastic_uniaxial_strain(model, inputs)
    # test_linear_elastic_uniaxial_stress(model, inputs)
    test_linear_elastic_energy(model, inputs)
    test_linear_elastic_pk1_stress(model, inputs)
    test_linear_elastic_spatial_tangent(model, inputs)
    test_linear_elastic_p_wave_modulus(model, inputs)
    test_linear_elastic_precision_is_preserved(model, inputs)
end

#########################################################
# MooneyRivlin
#########################################################
function test_mooney_rivlin_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.25
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)
    _, _, C1, C2 = props

    # analytical Helmholtz free energy (isochoric invariants: I1_bar = I2_bar = 3 + γ^2)
    ψs_an = (C1 + C2) .* γs.^2
    ψs = helmholtz_free_energy.((model,), (props,), (Z_old,), (Z_new,), (Δt,), ∇us, (θ,))
    @test all(ψs_an .≈ ψs)

    # analytical Cauchy stress components
    σ_xy_an = 2 * (C1 + C2) .* γs
    σ_xx_an = (2/3) * (C1 + C2) .* γs.^2
    σ_yy_an = -(1/3) * (C1 + C2) .* γs.^2

    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_mooney_rivlin_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    κ, C1, C2 = props[2], props[3], props[4]

    # analytical Helmholtz free energy
    J = λs
    J_m_13 = 1.0 ./ cbrt.(J)
    J_m_23 = J_m_13 .* J_m_13
    J_m_43 = J_m_23 .* J_m_23
    I1 = λs.^2 .+ 2
    I2 = 0.5 * (I1.^2 .- λs.^4 .- 2.)
    I1_bar = J_m_23 .* I1
    I2_bar = J_m_23 .* J_m_23 .* 0.5 .* (I1.^2 .- (λs.^4 .+ 2))
    ψs_an = 0.5 * κ * (0.5 * (J.^2 .- 1) .- log.(J)) .+ C1 .* (I1_bar .- 3) .+ C2 .* (I2_bar .- 3)
    
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    # TODO
    # analytical Cauchy stress components (compressible uniaxial)
    σ_xx_an = 0.5 * κ .* (λs .- 1. ./ λs) +
          (2/3) * 2C1 .* (λs.^2 .- 1.) .* λs.^(-5/3) +
          (4/3) * C2 .* (λs.^2 .- 1.) .* λs.^(-7/3)

    σ_yy_an = 0.5 * κ .* (λs .- 1. ./ λs) -
          (1/3) * 2C1 .* (λs.^2 .- 1.) .* λs.^(-5/3) -
          (2/3) * C2 .* (λs.^2 .- 1.) .* λs.^(-7/3)

    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)

    # check AD vs analytic tangent and PK1 stress
    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_mooney_rivlin()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "C1"              => 0.5,
        "C2"              => 0.5
    )
    model = Hyperelastic(MooneyRivlin())
    # test_mooney_rivlin_simple_shear(model, inputs)
    test_mooney_rivlin_uniaxial_strain(model, inputs)
end

#########################################################
# NeoHookean
#########################################################
function test_neohookean_pure_shear_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.00
        1.0, 1.25
    end
    motion = PureShearStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> λ_func(x.time), history)

    κ, μ = props[2], props[3]

    ψs_an = 0.5 .* μ .* (λs.^2 .+ λs.^(-2) .- 2)
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = (μ / 3) * (0.5 * (λs.^2 .+ λs.^(-2)) .- 1)
    σ_yy_an = (μ / 3) * (0.5 * (λs.^2 .+ λs.^(-2)) .- 1)
    σ_zz_an = (μ / 3) * (2 .- λs.^2 .- λs.^(-2))
    σ_xy_an = (μ / 2) * (λs.^2 .- λs.^(-2))
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_zz_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_neohookean_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.25
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)
    κ, μ = props[2], props[3]

    ψs_an = 0.5 * μ * γs.^2
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = (2. / 3.) * μ * γs.^2
    σ_yy_an = -(1. / 3.) * μ * γs.^2
    σ_xy_an = μ * γs
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_neohookean_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    κ, μ = props[2], props[3]

    ψs_an = 0.5 * κ * (0.5 * (λs .* λs .- 1) .- log.(λs)) + 0.5 * μ * (λs.^(-2. / 3.) .* (λs.^2 .+ 2) .- 3)
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = 0.5 * κ .* (λs .- 1. ./ λs) +
              (2. / 3.) * μ .* (λs.^2 .- 1.) .* λs .^ (-5. / 3.)
    σ_yy_an = 0.5 * κ .* (λs .- 1. ./ λs) -
              (1. / 3.) * μ .* (λs.^2 .- 1.) .* λs .^ (-5. / 3.)
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

# `pk1_stress` must evaluate in whatever precision it is handed, not silently
# promote to Float64.  A single Float64 literal in the body (`0.5`, `1. / 3.`)
# is enough to promote the whole expression, and the result stays *correct* --
# it just costs full FP64 throughput, with no error and no failing test to show
# for it.  Reduced-precision callers rely on this: Carina drives its AMG
# smoother's matrix-free action in Float32, where FP64 runs at 1/32 rate on
# consumer GPUs, so a promotion here silently erases the entire speedup.
function test_neohookean_precision_is_preserved(model, inputs)
    props64 = Vector{Float64}(initialize_props(model, inputs))
    ∇u64 = Tensor{2, 3, Float64, 9}(ntuple(i -> 1.0e-3 * i, Val(9)))

    for T in (Float32, Float64)
        props = Vector{T}(props64)
        ∇u    = Tensor{2, 3, T, 9}(ntuple(i -> T(∇u64.data[i]), Val(9)))
        P = pk1_stress(model, props, zeros(0), zeros(0), zero(T), ∇u, zero(T))
        @test eltype(P) === T
    end

    # Float32 must also agree with Float64 to Float32 accuracy -- a type-stable
    # result computed from the wrong constants would pass the check above.
    #
    # Compared against the stress scale rather than componentwise: the small
    # off-diagonal entries carry meaningless relative error.  The tolerance is
    # set from the measured discrepancy (1.3e-5 of scale at this strain, worst
    # on the diagonal) with roughly a decade of headroom, not from eps(Float32).
    # The loss is cancellation, not rounding: the volumetric term forms J² − 1
    # with J ≈ 1.015, and the deviatoric term forms F − (I₁/3)F⁻ᵀ, both
    # differences of O(1) quantities yielding an O(1e-3) result.  That is the
    # same cancellation that makes Float32 unsuitable as a primary precision
    # near incompressibility, and the reason the reduced-precision action is
    # confined to preconditioning.
    P64 = pk1_stress(model, props64, zeros(0), zeros(0), 0.0, ∇u64, 0.0)
    P32 = pk1_stress(model, Vector{Float32}(props64), zeros(0), zeros(0), 0.0f0,
                     Tensor{2, 3, Float32, 9}(ntuple(i -> Float32(∇u64.data[i]), Val(9))),
                     0.0f0)
    @test maximum(abs, Float64.(P32.data) .- P64.data) <=
          1e-4 * maximum(abs, P64.data)
end

function test_neohookean()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )
    model = Hyperelastic(NeoHookean())
    test_neohookean_pure_shear_strain(model, inputs)
    test_neohookean_simple_shear(model, inputs)
    test_neohookean_uniaxial_strain(model, inputs)
    test_neohookean_precision_is_preserved(model, inputs)
end

#########################################################
# Saint Venant-Kirchoff
#########################################################
function test_saint_venant_kirchoff_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.5
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    γs = map(x -> x[1, 2], ∇us)

    λ, μ = props[2], props[3]

    ψs_an = 0.5 .* μ .* γs.^2 .+
            0.25 .* μ .* γs.^4 .+
            0.125 .* λ .* γs.^4
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = (2μ + 0.5λ) .* γs.^2 .+ (μ + 0.5λ) .* γs.^4
    σ_yy_an = (μ + 0.5λ) .* γs.^2
    σ_zz_an = 0.5λ .* γs.^2
    σ_xy_an = μ .* γs .+ 0.5 .* (λ .+ 2μ) .* γs.^3
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_zz_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_saint_venant_kirchoff_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    λ, μ = props[2], props[3]

    ψs_an = 0.125 .* λ .* (λs.^2 .- 1).^2 .+
            0.25  .* μ .* (λs.^2 .- 1).^2
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    σ_xx_an = 0.5 .* (λ + 2μ) .* λs .* (λs.^2 .- 1)
    σ_yy_an = 0.5 .* λ .* (λs.^2 .- 1) ./ λs
    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_saint_venant_kirchoff()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )
    model = Hyperelastic(SaintVenantKirchhoff())
    test_saint_venant_kirchoff_simple_shear(model, inputs)
    test_saint_venant_kirchoff_uniaxial_strain(model, inputs)
end

#########################################################
# SethHill
#########################################################
function test_seth_hill_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00
        1.0, 0.5
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)

    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)

    # AD of pk1_stress goes through the eigen-decomposition, so it is only valid
    # away from C = I at γ = 0; finite differences cover every point
    _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us[2:end], 0.0)
    _test_fd_equal_analytic_for_hyper(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_seth_hill_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 0.25
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)
    λs = map(x -> x[1, 1] + 1.0, ∇us)
    # λ, μ = props[1], props[2]
    κ, μ, m, n = props[2], props[3], props[4], props[5]

    Js = λs
    # volumetric energy
    ψs_vol = κ / (4 * m^2) * ((Js.^m .- 1).^2 .+ (Js.^(-m) .- 1).^2)

    # isochoric right Cauchy-Green
    C_xx = λs.^2
    C_yy = 1 .^2
    C_zz = 1 .^2
    Jm23 = Js.^(-2/3)
    Cbar_xx = C_xx .* Jm23
    Cbar_yy = C_yy .* Jm23
    Cbar_zz = C_zz .* Jm23

    # Deviatoric invariants
    trCbar_n    = Cbar_xx.^n .+ Cbar_yy.^n .+ Cbar_zz.^n
    trCbar_invn = Cbar_xx.^(-n) .+ Cbar_yy.^(-n) .+ Cbar_zz.^(-n)
    trCbar_2n   = Cbar_xx.^(2n) .+ Cbar_yy.^(2n) .+ Cbar_zz.^(2n)
    trCbar_inv2 = Cbar_xx.^(-2n) .+ Cbar_yy.^(-2n) .+ Cbar_zz.^(-2n)

    ψs_dev = μ / (4 * n^2) .* (trCbar_2n .+ trCbar_inv2 .- 2*trCbar_n .- 2*trCbar_invn .+ 6)

    ψs_an = ψs_vol + ψs_dev
    ψs = helmholtz_free_energy.((model,), (props,), (zeros(0),), (zeros(0),), (0.0,), ∇us, (0.0,))
    @test all(ψs_an .≈ ψs)

    # C has a repeated lateral eigenvalue throughout, so only finite differences apply
    _test_fd_equal_analytic_for_hyper(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_seth_hill()
    inputs_neohookean = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "m"               => 1.0,
        "n"               => 1.0
    )
    inputs_1_2 = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "m"               => 1.0,
        "n"               => 2.0
    )
    inputs_2_1 = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "m"               => 2.0,
        "n"               => 1.0
    )
    inputs_2_2 = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "m"               => 2.0,
        "n"               => 2.0
    )
    model = Hyperelastic(SethHill())
    test_seth_hill_simple_shear(model, inputs_neohookean)
    test_seth_hill_uniaxial_strain(model, inputs_neohookean)

    test_seth_hill_simple_shear(model, inputs_1_2)
    test_seth_hill_uniaxial_strain(model, inputs_1_2)

    test_seth_hill_simple_shear(model, inputs_2_1)
    test_seth_hill_uniaxial_strain(model, inputs_2_1)

    test_seth_hill_simple_shear(model, inputs_2_2)
    test_seth_hill_uniaxial_strain(model, inputs_2_2)
end

#########################################################
# property names
#########################################################
const _property_name_inputs = Dict(
    "density"         => 1.0,
    "Young's modulus" => 1.0,
    "Poisson's ratio" => 0.3,
    "n"               => 4.0,
    "Jm"              => 13.0,
    "C1"              => 0.15,
    "C2"              => 0.05,
    "m"               => 2.0
)

const _expected_property_names = [
    (ArrudaBoyce(),          ["bulk modulus", "shear modulus", "n"]),
    (Gent(),                 ["bulk modulus", "shear modulus", "Jm"]),
    (Hencky(),               ["bulk modulus", "shear modulus"]),
    (LinearElasticity(),     ["Lamé's first constant", "shear modulus"]),
    (MooneyRivlin(),         ["bulk modulus", "C1", "C2"]),
    (NeoHookean(),           ["bulk modulus", "shear modulus"]),
    (SaintVenantKirchhoff(), ["Lamé's first constant", "shear modulus"]),
    (SethHill(),             ["bulk modulus", "shear modulus", "m", "n"])
]

# value each name should describe, from the elastic constants or the raw inputs
function _expected_property_value(name, inputs)
    ec = CM.ElasticConstants(inputs)
    name == "bulk modulus"          && return ec.κ
    name == "shear modulus"         && return ec.μ
    name == "Lamé's first constant" && return ec.λ
    return inputs[name]
end

function test_hyperelastic_property_names()
    for (mod, expected) in _expected_property_names
        @testset "$(nameof(typeof(mod)))" begin
            names = property_names(mod)
            @test names isa Vector{String}
            @test names == expected
            @test allunique(names)
            @test length(names) == num_properties(mod)

            props = initialize_props(mod, _property_name_inputs)
            @test length(props) == length(names)
            for (name, value) in zip(names, props)
                # ArrudaBoyce stores √n in the slot named "n"
                if mod isa ArrudaBoyce && name == "n"
                    @test_broken value ≈ _expected_property_value(name, _property_name_inputs)
                else
                    @test value ≈ _expected_property_value(name, _property_name_inputs)
                end
            end

            # the Hyperelastic wrapper prepends density
            model = Hyperelastic(mod)
            @test property_names(model) == ["density"; expected]
            @test length(property_names(model)) == num_properties(model)
            @test length(initialize_props(model, _property_name_inputs)) == num_properties(model)
            @test initialize_props(model, _property_name_inputs)[1] ≈ _property_name_inputs["density"]
        end
    end
end

#########################################################
# p-wave moduli
#########################################################
# Every module shares E and ν (MooneyRivlin with 2(C1 + C2) = μ), so each should
# give M = E(1 − ν)/((1 + ν)(1 − 2ν)), which must also match the small-strain
# stiffness A₁₁₁₁ = ∂P₁₁/∂F₁₁ at F = I.
struct _NoPWaveModulus <: CM.AbstractHyperelasticity end

const _p_wave_E, _p_wave_ν = 1.0, 0.3
const _p_wave_μ = _p_wave_E / (2 * (1 + _p_wave_ν))
const _p_wave_inputs = Dict(
    "density"         => 1.0,
    "Young's modulus" => _p_wave_E,
    "Poisson's ratio" => _p_wave_ν,
    "n"               => 25.0,
    "Jm"              => 13.0,
    "C1"              => 0.15,
    "C2"              => _p_wave_μ / 2 - 0.15,
    "m"               => 2.0
)

# Known disagreements:
#   MooneyRivlin  uses (4/3)(C1 + C2), but its shear modulus is 2(C1 + C2)
#   ArrudaBoyce   returns κ + 4μ/3, but the model's initial shear modulus is
#                 μ(1 + 3/(5n) + ...), so it is stiffer than its p_wave_modulus
#   SethHill      returns κ + 4μ/3, but its deviatoric energy has shear modulus 2μ
const _p_wave_formula_wrong = (MooneyRivlin,)
const _p_wave_model_stiffer = (ArrudaBoyce, MooneyRivlin, SethHill)

function _fd_A1111_at_reference(mod, props; h = 1e-6)
    e11 = Tensor{2, 3, Float64, 9}((1., 0., 0., 0., 0., 0., 0., 0., 0.))
    return (pk1_stress(mod, props, h * e11, 0.0)[1, 1] - pk1_stress(mod, props, -h * e11, 0.0)[1, 1]) / (2h)
end

function test_hyperelastic_p_wave_moduli()
    M_expected = _p_wave_E * (1 - _p_wave_ν) / ((1 + _p_wave_ν) * (1 - 2_p_wave_ν))
    for (mod, _) in _expected_property_names
        @testset "$(nameof(typeof(mod)))" begin
            props = initialize_props(mod, _p_wave_inputs)
            M = p_wave_modulus(mod, props)
            @test M isa Float64
            @test M > 0
            if mod isa Union{_p_wave_formula_wrong...}
                @test_broken M ≈ M_expected
            else
                @test M ≈ M_expected
            end
            if mod isa Union{_p_wave_model_stiffer...}
                @test_broken isapprox(M, _fd_A1111_at_reference(mod, props); rtol = 1e-8)
            else
                @test isapprox(M, _fd_A1111_at_reference(mod, props); rtol = 1e-8)
            end

            model = Hyperelastic(mod)
            @test p_wave_modulus(model, initialize_props(model, _p_wave_inputs)) == M
        end
    end
    @test_throws CM.UnImplementedMethodError p_wave_modulus(_NoPWaveModulus(), [1.0])
end

function test_hyperelastic_models()
    @testset "Property names" test_hyperelastic_property_names()
    @testset "p-wave moduli" test_hyperelastic_p_wave_moduli()
    test_arruda_boyce()
    test_gent()
    test_hencky()
    test_linear_elastic()
    test_mooney_rivlin()
    test_neohookean()
    test_saint_venant_kirchoff()
    test_seth_hill()
end

test_hyperelastic_models()
