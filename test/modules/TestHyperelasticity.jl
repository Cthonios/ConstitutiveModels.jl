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
function test_hencky_simple_shear(model, inputs)
    props = initialize_props(model, inputs)
    γ_func = @piecewise_linear begin
        0.0, 0.00005
        1.0, 0.05
    end
    motion = SimpleShear(γ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)

    κ, μ = props[2], props[3]
    σs_an = map(∇us) do ∇u
        F   = ∇u + one(∇u)
        J   = det(F)
        C   = tdot(F)
        IC  = inv(C)
        E   = 0.5 * log(C)
        A   = κ * tr(E) * one(C) + 2μ * dev(E)
        S   = IC ⋅ A
        σ   = symmetric((1 / J) * F ⋅ S ⋅ transpose(F))
        return σ
    end
    σ_xx_an = map(x -> x[1, 1], σs_an)
    σ_yy_an = map(x -> x[2, 2], σs_an)
    σ_zz_an = map(x -> x[3, 3], σs_an)
    σ_xy_an = map(x -> x[1, 2], σs_an)

    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an, σ_zz_an, σ_xy_an)

    _test_ad_equal_analytic_for_hyper_material_tangent(
        model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0;
        atol = 1e-9, rtol=1e-9
    )
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_hencky_uniaxial_strain(model, inputs)
    props = initialize_props(model, inputs)
    λ_func = @piecewise_linear begin
        0.0, 1.00
        1.0, 4.00
    end
    motion = UniaxialStrain(λ_func)
    history = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)
    ∇us = map(x -> x.kinematics, history)
    σs = map(x -> x.material_output, history)

    κ, μ = props[2], props[3]
    σs_an = map(∇us) do ∇u
        F   = ∇u + one(∇u)
        J   = det(F)
        C   = tdot(F)
        IC  = inv(C)
        E   = 0.5 * log(C)
        A   = κ * tr(E) * one(C) + 2μ * dev(E)
        S   = IC ⋅ A
        σ   = symmetric((1 / J) * F ⋅ S ⋅ transpose(F))
        return σ
    end
    σ_xx_an = map(x -> x[1, 1], σs_an)
    σ_yy_an = map(x -> x[2, 2], σs_an)

    test_stress_eq(motion, σs, σ_xx_an, σ_yy_an)

    # _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    # _test_ad_equal_analytic_for_hyper_material_tangent(
    #     model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0;
    #     atol = 1e-9, rtol=1e-9
    # )
    # _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
end

function test_hencky()
    inputs = Dict(
        "density"         => 1e3,
        "Young's modulus" => 70.0e3,
        "Poisson's ratio" => 0.3
    )
    model = Hyperelastic(Hencky())
    test_hencky_simple_shear(model, inputs)
    test_hencky_uniaxial_strain(model, inputs)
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

    # _test_ad_equal_analytic_for_hyper_material_tangent(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
    _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, zeros(0), zeros(0), 0.0, ∇us, 0.0)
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

    # _test_ad_equal_analytic_for_hyper(model, props, Δt, ∇us, θ, Z_old, Z_new)
    # _test_ad_equal_analytic_for_hyper_pk1_stress(model, props, Δt, ∇us, θ, Z_old, Z_new)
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

function test_hyperelastic_models()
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
