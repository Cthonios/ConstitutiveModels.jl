# Mooney-Rivlin
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["MooneyRivlin.jl"]
```

The Cauchy stress is

``\mathbf{\sigma} = \frac{1}{2}\kappa\left(J - \frac{1}{J}\right)\mathbf{I}
                  + \frac{2C_1}{J^{5/3}}\text{dev}\left(\mathbf{b}\right)
                  + \frac{2C_2}{J^{7/3}}\text{dev}\left(I_1\mathbf{b} - \mathbf{b}^2\right)``

where ``\mathbf{b} = \mathbf{F}\mathbf{F}^T``. Setting ``C_2 = 0`` and ``C_1 = \mu / 2`` recovers NeoHookean.

## Pure Shear Strain
### Analytic Solution
``\mathbf{\sigma}_{11} = \frac{2}{3}\left(C_1 - C_2\right)\left[\frac{1}{2}\left(\lambda^2 + \lambda^{-2}\right) - 1\right]``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{11}``

``\mathbf{\sigma}_{33} = \frac{2}{3}\left(C_1 - C_2\right)\left(2 - \lambda^2 - \lambda^{-2}\right)``

``\mathbf{\sigma}_{12} = \left(C_1 + C_2\right)\left(\lambda^2 - \lambda^{-2}\right)``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the pure shear strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function mooney_rivlin_pure_shear_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "C1"              => 0.15,
        "C2"              => 0.05
    )

    model = Hyperelastic(MooneyRivlin())
    motion = PureShearStrain(t -> 1 + 1.25t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ts = map(x -> x.time, out)
    ∇us = map(x -> x.kinematics, out)
    λs = map(t -> 1 + 1.25t, ts)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    C1, C2 = props[3], props[4]
    σ_11s_an = (2 / 3) * (C1 - C2) * (0.5 * (λs.^2 .+ λs.^(-2)) .- 1)
    σ_33s_an = (2 / 3) * (C1 - C2) * (2 .- λs.^2 .- λs.^(-2))
    σ_12s_an = (C1 + C2) * (λs.^2 .- λs.^(-2))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_33s_an, σ_12s_an)
end
mooney_rivlin_pure_shear_strain()
```

## Simple Shear
### Analytic Solution
``\mathbf{\sigma}_{11} = \frac{2}{3}\left(2C_1 + C_2\right)\gamma^2``

``\mathbf{\sigma}_{22} = -\frac{2}{3}\left(C_1 + 2C_2\right)\gamma^2``

``\mathbf{\sigma}_{33} = -\frac{2}{3}\left(C_1 - C_2\right)\gamma^2``

``\mathbf{\sigma}_{12} = 2\left(C_1 + C_2\right)\gamma``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the simple shear boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function mooney_rivlin_simple_shear()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "C1"              => 0.15,
        "C2"              => 0.05
    )

    model = Hyperelastic(MooneyRivlin())
    motion = SimpleShear(t -> t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    γs = map(x -> x[1, 2], ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    C1, C2 = props[3], props[4]
    σ_11s_an = (2. / 3.) * (2C1 + C2) * γs.^2
    σ_22s_an = -(2. / 3.) * (C1 + 2C2) * γs.^2
    σ_12s_an = 2 * (C1 + C2) * γs

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an, σ_12s_an)
end
mooney_rivlin_simple_shear()
```

## Uniaxial Strain
### Analytic solution
``\mathbf{\sigma}_{11} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) + \frac{4}{3}\left(\lambda^2 - 1\right)\left(C_1\lambda^{-5/3} + C_2\lambda^{-7/3}\right)``

``\mathbf{\sigma}_{22} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) - \frac{2}{3}\left(\lambda^2 - 1\right)\left(C_1\lambda^{-5/3} + C_2\lambda^{-7/3}\right)``

``\mathbf{\sigma}_{33} = \mathbf{\sigma_{22}}``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function mooney_rivlin_uniaxial_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "C1"              => 0.15,
        "C2"              => 0.05
    )

    model = Hyperelastic(MooneyRivlin())
    motion = UniaxialStrain(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    κ, C1, C2 = props[2], props[3], props[4]
    g = C1 * λs.^(-5. / 3.) .+ C2 * λs.^(-7. / 3.)

    σ_11s_an = 0.5 * κ * (λs .- 1 ./ λs) .+ (4. / 3.) * (λs.^2 .- 1.) .* g
    σ_22s_an = 0.5 * κ * (λs .- 1 ./ λs) .- (2. / 3.) * (λs.^2 .- 1.) .* g

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
mooney_rivlin_uniaxial_strain()
```

## Uniaxial Stress
### Analytic solution
With ``\mathbf{F} = \text{diag}\left(\lambda, \lambda_t, \lambda_t\right)``, ``J = \lambda\lambda_t^2`` and
``g = C_1 J^{-5/3} + C_2 J^{-7/3}\lambda_t^2``, the lateral stretch ``\lambda_t`` is the root of

``\mathbf{\sigma}_{22} = \frac{1}{2}\kappa\left(J - \frac{1}{J}\right) - \frac{2}{3}\left(\lambda^2 - \lambda_t^2\right)g = 0``

which has no closed form for a compressible model and is found with a scalar root solve. The axial stress is then

``\mathbf{\sigma}_{11} = 2\left(\lambda^2 - \lambda_t^2\right)g``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial stress boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function bisect(f, a, b)
    for _ in 1:100
        c = 0.5 * (a + b)
        sign(f(c)) == sign(f(a)) ? (a = c) : (b = c)
    end
    return 0.5 * (a + b)
end

function mooney_rivlin_uniaxial_stress()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3,
        "C1"              => 0.15,
        "C2"              => 0.05
    )

    model = Hyperelastic(MooneyRivlin())
    motion = UniaxialStressDisplacementControl(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    κ, C1, C2 = props[2], props[3], props[4]

    g(λ, λt) = begin
        J = λ * λt^2
        C1 * J^(-5. / 3.) + C2 * J^(-7. / 3.) * λt^2
    end
    σ_22(λ, λt) = begin
        J = λ * λt^2
        0.5 * κ * (J - 1 / J) - (2. / 3.) * (λ^2 - λt^2) * g(λ, λt)
    end
    λts = map(λ -> bisect(λt -> σ_22(λ, λt), 1e-3, 10.), λs)

    σ_11s_an = 2 * (λs.^2 .- λts.^2) .* g.(λs, λts)
    σ_22s_an = zeros(length(λs))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
mooney_rivlin_uniaxial_stress()
```
