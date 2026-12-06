# Arruda-Boyce
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["ArrudaBoyce.jl"]
```

The deviatoric response has the same form as NeoHookean with the shear modulus replaced by the
effective modulus ``\mu_e = 2\partial\psi_{dev}/\partial\bar{I}_1``

``\mathbf{\sigma} = \frac{1}{2}\kappa\left(J - \frac{1}{J}\right)\mathbf{I} + \frac{\mu_e}{J^{5/3}}\text{dev}\left(\mathbf{b}\right)``

With ``y = \sqrt{\bar{I}_1 / 3} / \sqrt{n}``, ``\beta = \mathcal{L}^{-1}\left(y\right)`` (Treloar approximation) and
``\beta' = d\mathcal{L}^{-1}/dy``,

``\mu_e = \frac{\mu}{3y}\left[\beta + \beta'\left(y - \mathcal{L}\left(\beta\right)\right)\right]``

where ``\mathcal{L}\left(\beta\right) = \coth\beta - 1/\beta``. The second term accounts for the error in the
approximate inverse. With an exact inverse it vanishes and ``\mu_e = \mu\beta / 3y``.

The examples below share the following setup.
```@example arruda_boyce
using ConstitutiveModels
using Plots

inputs = Dict(
    "density"         => 1.0,
    "Young's modulus" => 1.0,
    "Poisson's ratio" => 0.3,
    "n"               => 8.0
)
model = Hyperelastic(ArrudaBoyce())
props = initialize_props(model, inputs)
κ, μ, sqrt_n = props[2], props[3], props[4]

function effective_modulus(I_1_bar)
    y  = sqrt(I_1_bar / 3) / sqrt_n
    D  = 1 - (3 / 5 * y^2 + 36 / 175 * y^4 + 108 / 875 * y^6)
    β  = 3 * y / D
    dβ = 3 * (1 + 3 / 5 * y^2 + 108 / 175 * y^4 + 108 / 175 * y^6) / D^2
    ε  = y - (coth(β) - 1 / β)
    return μ * (β + dβ * ε) / (3 * y)
end

function bisect(f, a, b)
    for _ in 1:100
        c = 0.5 * (a + b)
        sign(f(c)) == sign(f(a)) ? (a = c) : (b = c)
    end
    return 0.5 * (a + b)
end
nothing # hide
```

## Pure Shear Strain
### Analytic Solution
``\bar{I}_1 = \lambda^2 + \lambda^{-2} + 1``

``\mathbf{\sigma}_{11} = \frac{\mu_e}{3}\left[\frac{1}{2}\left(\lambda^2 + \lambda^{-2}\right) - 1\right]``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{11}``

``\mathbf{\sigma}_{33} = \frac{\mu_e}{3}\left(2 - \lambda^2 - \lambda^{-2}\right)``

``\mathbf{\sigma}_{12} = \frac{\mu_e}{2}\left(\lambda^2 - \lambda^{-2}\right)``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the pure shear strain boundary value problem in displacement control.
```@example arruda_boyce
function arruda_boyce_pure_shear_strain()
    motion = PureShearStrain(t -> 1 + 1.25t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ts = map(x -> x.time, out)
    ∇us = map(x -> x.kinematics, out)
    λs = map(t -> 1 + 1.25t, ts)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    μs = effective_modulus.(λs.^2 .+ λs.^(-2) .+ 1)
    σ_11s_an = (μs / 3) .* (0.5 * (λs.^2 .+ λs.^(-2)) .- 1)
    σ_33s_an = (μs / 3) .* (2 .- λs.^2 .- λs.^(-2))
    σ_12s_an = (μs / 2) .* (λs.^2 .- λs.^(-2))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_33s_an, σ_12s_an)
end
arruda_boyce_pure_shear_strain()
```

## Simple Shear
### Analytic Solution
``\bar{I}_1 = 3 + \gamma^2``

``\mathbf{\sigma}_{11} = \frac{2}{3}\mu_e\gamma^2``

``\mathbf{\sigma}_{22} = -\frac{1}{3}\mu_e\gamma^2``

``\mathbf{\sigma}_{33} = \mathbf{\sigma_{22}}``

``\mathbf{\sigma}_{12} = \mu_e\gamma``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the simple shear boundary value problem in displacement control.
```@example arruda_boyce
function arruda_boyce_simple_shear()
    motion = SimpleShear(t -> t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    γs = map(x -> x[1, 2], ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    μs = effective_modulus.(3 .+ γs.^2)
    σ_11s_an = (2. / 3.) * μs .* γs.^2
    σ_22s_an = -(1. / 3.) * μs .* γs.^2
    σ_12s_an = μs .* γs

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an, σ_12s_an)
end
arruda_boyce_simple_shear()
```

## Uniaxial Strain
### Analytic solution
``\bar{I}_1 = \lambda^{-2/3}\left(\lambda^2 + 2\right)``

``\mathbf{\sigma}_{11} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) + \frac{2}{3}\mu_e\left(\lambda^2 - 1\right)\lambda^{-5/3}``

``\mathbf{\sigma}_{22} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) - \frac{1}{3}\mu_e\left(\lambda^2 - 1\right)\lambda^{-5/3}``

``\mathbf{\sigma}_{33} = \mathbf{\sigma_{22}}``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial strain boundary value problem in displacement control.
```@example arruda_boyce
function arruda_boyce_uniaxial_strain()
    motion = UniaxialStrain(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    μs = effective_modulus.(λs.^(-2. / 3.) .* (λs.^2 .+ 2))
    σ_11s_an = 0.5 * κ * (λs .- 1 ./ λs) .+
               (2. / 3.) * μs .* (λs.^2 .- 1.) .* λs.^(-5. / 3.)
    σ_22s_an = 0.5 * κ * (λs .- 1 ./ λs) .-
               (1. / 3.) * μs .* (λs.^2 .- 1.) .* λs.^(-5. / 3.)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
arruda_boyce_uniaxial_strain()
```

## Uniaxial Stress
### Analytic solution
With ``\mathbf{F} = \text{diag}\left(\lambda, \lambda_t, \lambda_t\right)``, ``J = \lambda\lambda_t^2`` and
``\bar{I}_1 = J^{-2/3}\left(\lambda^2 + 2\lambda_t^2\right)``, the lateral stretch ``\lambda_t`` is the root of

``\mathbf{\sigma}_{22} = \frac{1}{2}\kappa\left(J - \frac{1}{J}\right) - \frac{1}{3}\mu_e J^{-5/3}\left(\lambda^2 - \lambda_t^2\right) = 0``

which has no closed form for a compressible model and is found with a scalar root solve. The axial stress is then

``\mathbf{\sigma}_{11} = \mu_e J^{-5/3}\left(\lambda^2 - \lambda_t^2\right)``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial stress boundary value problem in displacement control.
```@example arruda_boyce
function arruda_boyce_uniaxial_stress()
    motion = UniaxialStressDisplacementControl(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    I_1_bar(λ, λt) = (λ * λt^2)^(-2. / 3.) * (λ^2 + 2 * λt^2)
    σ_22(λ, λt) = begin
        J = λ * λt^2
        0.5 * κ * (J - 1 / J) -
        (1. / 3.) * effective_modulus(I_1_bar(λ, λt)) * J^(-5. / 3.) * (λ^2 - λt^2)
    end
    λts = map(λ -> bisect(λt -> σ_22(λ, λt), 1e-3, 10.), λs)
    Js = λs .* λts.^2

    σ_11s_an = effective_modulus.(I_1_bar.(λs, λts)) .* Js.^(-5. / 3.) .* (λs.^2 .- λts.^2)
    σ_22s_an = zeros(length(λs))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
arruda_boyce_uniaxial_stress()
```
