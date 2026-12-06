# Hencky
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["Hencky.jl"]
```

With the left stretch ``\mathbf{V}`` and the logarithmic principal strains ``\varepsilon_i = \ln\lambda_i``,
the Cauchy stress is

``\mathbf{\sigma} = \frac{1}{J}\left[\kappa\ln J\,\mathbf{I} + 2\mu\,\text{dev}\left(\ln\mathbf{V}\right)\right]``

so for a motion with principal stretches ``\lambda_1, \lambda_2, \lambda_3`` and ``\ln J = \varepsilon_1 + \varepsilon_2 + \varepsilon_3``

``\mathbf{\sigma}_{i} = \frac{1}{J}\left[\kappa\ln J + 2\mu\left(\varepsilon_i - \frac{1}{3}\ln J\right)\right]``

## Pure Shear Strain
### Analytic Solution
``J = 1`` and ``\ln\mathbf{V} = \ln\lambda\left(\mathbf{e}_1\otimes\mathbf{e}_2 + \mathbf{e}_2\otimes\mathbf{e}_1\right)``, so

``\mathbf{\sigma}_{12} = 2\mu\ln\lambda``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the pure shear strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function hencky_pure_shear_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(Hencky())
    motion = PureShearStrain(t -> 1 + 1.25t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ts = map(x -> x.time, out)
    ∇us = map(x -> x.kinematics, out)
    λs = map(t -> 1 + 1.25t, ts)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    μ = props[3]
    σ_11s_an = zeros(length(λs))
    σ_33s_an = zeros(length(λs))
    σ_12s_an = 2μ * log.(λs)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_33s_an, σ_12s_an)
end
hencky_pure_shear_strain()
```

## Simple Shear
### Analytic Solution
``J = 1`` and ``\mathbf{V}`` has principal stretches ``\lambda``, ``1/\lambda`` and ``1`` with

``\lambda = \frac{\gamma}{2} + \sqrt{1 + \frac{\gamma^2}{4}}``

whose in-plane principal directions are rotated by ``\theta`` with ``\tan 2\theta = 2/\gamma``, so

``\mathbf{\sigma}_{11} = 2\mu\ln\lambda\cos 2\theta = \frac{2\mu\gamma\ln\lambda}{\sqrt{4 + \gamma^2}}``

``\mathbf{\sigma}_{22} = -\mathbf{\sigma}_{11}``

``\mathbf{\sigma}_{12} = 2\mu\ln\lambda\sin 2\theta = \frac{4\mu\ln\lambda}{\sqrt{4 + \gamma^2}}``

All other components are zero, including ``\mathbf{\sigma}_{33}``

### Verification
Here is a comparison of an analytic solution to the simple shear boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function hencky_simple_shear()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(Hencky())
    motion = SimpleShear(t -> t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    γs = map(x -> x[1, 2], ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    μ = props[3]
    λs = γs / 2 .+ sqrt.(1 .+ γs.^2 / 4)
    σ_11s_an = 2μ * γs .* log.(λs) ./ sqrt.(4 .+ γs.^2)
    σ_22s_an = -σ_11s_an
    σ_12s_an = 4μ * log.(λs) ./ sqrt.(4 .+ γs.^2)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an, σ_12s_an)
end
hencky_simple_shear()
```

## Uniaxial Strain
### Analytic solution
``J = \lambda`` and ``\ln\mathbf{V} = \text{diag}\left(\ln\lambda, 0, 0\right)``, so

``\mathbf{\sigma}_{11} = \left(\kappa + \frac{4}{3}\mu\right)\frac{\ln\lambda}{\lambda}``

``\mathbf{\sigma}_{22} = \left(\kappa - \frac{2}{3}\mu\right)\frac{\ln\lambda}{\lambda}``

``\mathbf{\sigma}_{33} = \mathbf{\sigma_{22}}``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function hencky_uniaxial_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(Hencky())
    motion = UniaxialStrain(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    κ, μ = props[2], props[3]
    σ_11s_an = (κ + (4. / 3.) * μ) * log.(λs) ./ λs
    σ_22s_an = (κ - (2. / 3.) * μ) * log.(λs) ./ λs

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
hencky_uniaxial_strain()
```

## Uniaxial Stress
### Analytic solution
With ``\mathbf{F} = \text{diag}\left(\lambda, \lambda_t, \lambda_t\right)``, the condition
``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0`` is linear in the logarithmic strains,

``\kappa\left(\ln\lambda + 2\ln\lambda_t\right) - \frac{2}{3}\mu\left(\ln\lambda - \ln\lambda_t\right) = 0``

so unlike most compressible models the lateral stretch has a closed form, ``\lambda_t = \lambda^{-\nu}``, with
Poisson's ratio ``\nu = \frac{3\kappa - 2\mu}{2\left(3\kappa + \mu\right)}``. Then ``J = \lambda^{1 - 2\nu}`` and, with Young's modulus ``E``,

``\mathbf{\sigma}_{11} = \frac{E\ln\lambda}{\lambda^{1 - 2\nu}}``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial stress boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function hencky_uniaxial_stress()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(Hencky())
    motion = UniaxialStressDisplacementControl(t -> 1 + 1.5t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    E, ν = inputs["Young's modulus"], inputs["Poisson's ratio"]
    σ_11s_an = E * log.(λs) ./ λs.^(1 - 2ν)
    σ_22s_an = zeros(length(λs))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
hencky_uniaxial_stress()
```
