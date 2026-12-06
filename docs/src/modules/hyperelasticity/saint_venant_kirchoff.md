# Saint Venant-Kirchoff
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["SaintVenantKirchhoff.jl"]
```

With the Green-Lagrange strain ``\mathbf{E} = \frac{1}{2}\left(\mathbf{C} - \mathbf{I}\right)`` and Lamé constants ``\Lambda`` and ``\mu``,

``\mathbf{S} = \Lambda\,tr\left(\mathbf{E}\right)\mathbf{I} + 2\mu\mathbf{E}, \qquad \mathbf{\sigma} = \frac{1}{J}\mathbf{F}\mathbf{S}\mathbf{F}^T``

For a motion with principal stretches ``\lambda_i`` aligned with ``\mathbf{S}``, the principal stresses are
``\mathbf{\sigma}_i = \lambda_i^2 \mathbf{S}_i / J`` with ``\mathbf{E}_i = \frac{1}{2}\left(\lambda_i^2 - 1\right)``.

## Pure Shear Strain
### Analytic Solution
``J = 1`` and the principal stretches ``\lambda``, ``1/\lambda`` and ``1`` act along directions rotated by ``45^\circ``. With
``\mathbf{E}_a = \frac{1}{2}\left(\lambda^2 - 1\right)``, ``\mathbf{E}_b = \frac{1}{2}\left(\lambda^{-2} - 1\right)`` and
``\mathbf{\sigma}_a = \lambda^2\left[\Lambda\left(\mathbf{E}_a + \mathbf{E}_b\right) + 2\mu\mathbf{E}_a\right]``,
``\mathbf{\sigma}_b = \lambda^{-2}\left[\Lambda\left(\mathbf{E}_a + \mathbf{E}_b\right) + 2\mu\mathbf{E}_b\right]``,

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_{22} = \frac{1}{2}\left(\mathbf{\sigma}_a + \mathbf{\sigma}_b\right)``

``\mathbf{\sigma}_{33} = \Lambda\left(\mathbf{E}_a + \mathbf{E}_b\right)``

``\mathbf{\sigma}_{12} = \frac{1}{2}\left(\mathbf{\sigma}_a - \mathbf{\sigma}_b\right)``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the pure shear strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function saint_venant_kirchhoff_pure_shear_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(SaintVenantKirchhoff())
    motion = PureShearStrain(t -> 1 + 1.25t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ts = map(x -> x.time, out)
    ∇us = map(x -> x.kinematics, out)
    λs = map(t -> 1 + 1.25t, ts)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    Λ, μ = props[2], props[3]
    E_as = 0.5 * (λs.^2 .- 1)
    E_bs = 0.5 * (λs.^(-2) .- 1)
    σ_as = λs.^2 .* (Λ * (E_as .+ E_bs) .+ 2μ * E_as)
    σ_bs = λs.^(-2) .* (Λ * (E_as .+ E_bs) .+ 2μ * E_bs)

    σ_11s_an = 0.5 * (σ_as .+ σ_bs)
    σ_33s_an = Λ * (E_as .+ E_bs)
    σ_12s_an = 0.5 * (σ_as .- σ_bs)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_33s_an, σ_12s_an)
end
saint_venant_kirchhoff_pure_shear_strain()
```

## Simple Shear
### Analytic Solution
``J = 1``, ``tr\left(\mathbf{E}\right) = \frac{1}{2}\gamma^2``, and

``\mathbf{\sigma}_{11} = \frac{1}{2}\Lambda\gamma^2\left(1 + \gamma^2\right) + 2\mu\gamma^2 + \mu\gamma^4``

``\mathbf{\sigma}_{22} = \frac{1}{2}\Lambda\gamma^2 + \mu\gamma^2``

``\mathbf{\sigma}_{33} = \frac{1}{2}\Lambda\gamma^2``

``\mathbf{\sigma}_{12} = \mu\gamma + \frac{1}{2}\Lambda\gamma^3 + \mu\gamma^3``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the simple shear boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function saint_venant_kirchhoff_simple_shear()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(SaintVenantKirchhoff())
    motion = SimpleShear(t -> t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    γs = map(x -> x[1, 2], ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    Λ, μ = props[2], props[3]
    σ_11s_an = 0.5 * Λ * γs.^2 .* (1 .+ γs.^2) .+ 2μ * γs.^2 .+ μ * γs.^4
    σ_22s_an = 0.5 * Λ * γs.^2 .+ μ * γs.^2
    σ_12s_an = μ * γs .+ 0.5 * Λ * γs.^3 .+ μ * γs.^3

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an, σ_12s_an)
end
saint_venant_kirchhoff_simple_shear()
```

## Uniaxial Strain
### Analytic solution
``J = \lambda`` and ``\mathbf{E}_{11} = \frac{1}{2}\left(\lambda^2 - 1\right)`` is the only non-zero strain, so

``\mathbf{\sigma}_{11} = \frac{1}{2}\left(\Lambda + 2\mu\right)\lambda\left(\lambda^2 - 1\right)``

``\mathbf{\sigma}_{22} = \frac{\Lambda\left(\lambda^2 - 1\right)}{2\lambda}``

``\mathbf{\sigma}_{33} = \mathbf{\sigma_{22}}``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial strain boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function saint_venant_kirchhoff_uniaxial_strain()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(SaintVenantKirchhoff())
    motion = UniaxialStrain(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    props = initialize_props(model, inputs)
    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    Λ, μ = props[2], props[3]
    σ_11s_an = 0.5 * (Λ + 2μ) * λs .* (λs.^2 .- 1)
    σ_22s_an = Λ * (λs.^2 .- 1) ./ (2λs)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
saint_venant_kirchhoff_uniaxial_strain()
```

## Uniaxial Stress
### Analytic solution
With ``\mathbf{F} = \text{diag}\left(\lambda, \lambda_t, \lambda_t\right)``, the condition ``\mathbf{S}_{22} = 0`` is linear in the
Green-Lagrange strains, so the lateral stretch has a closed form,

``\lambda_t^2 = 1 - \nu\left(\lambda^2 - 1\right)``

with Poisson's ratio ``\nu = \Lambda / 2\left(\Lambda + \mu\right)``. Then ``\mathbf{S}_{11} = E\,\mathbf{E}_{11}`` with Young's modulus ``E``, and

``\mathbf{\sigma}_{11} = \frac{E\lambda\left(\lambda^2 - 1\right)}{2\lambda_t^2}``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0``

All other components are zero. The lateral stretch vanishes at ``\lambda^2 = 1 + 1/\nu``, so the example stays below it.

### Verification
Here is a comparison of an analytic solution to the uniaxial stress boundary value problem in displacement control.
```@example
using ConstitutiveModels
using Plots

function saint_venant_kirchhoff_uniaxial_stress()
    inputs = Dict(
        "density"         => 1.0,
        "Young's modulus" => 1.0,
        "Poisson's ratio" => 0.3
    )

    model = Hyperelastic(SaintVenantKirchhoff())
    motion = UniaxialStressDisplacementControl(t -> 1 + 0.8t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    E, ν = inputs["Young's modulus"], inputs["Poisson's ratio"]
    λ_t2s = 1 .- ν * (λs.^2 .- 1)
    σ_11s_an = E * λs .* (λs.^2 .- 1) ./ (2λ_t2s)
    σ_22s_an = zeros(length(λs))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
saint_venant_kirchhoff_uniaxial_stress()
```
