# Seth-Hill
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["SethHill.jl"]
```

The energy splits into a volumetric part with exponent ``m`` and an isochoric part with exponent ``n``,

``W = \frac{\kappa}{4m^2}\left[\left(J^m - 1\right)^2 + \left(J^{-m} - 1\right)^2\right]
    + \frac{\mu}{4n^2}\left[tr\left(\bar{\mathbf{C}}^{2n}\right) + tr\left(\bar{\mathbf{C}}^{-2n}\right) - 2\,tr\left(\bar{\mathbf{C}}^{n}\right) - 2\,tr\left(\bar{\mathbf{C}}^{-n}\right) + 6\right]``

with ``\bar{\mathbf{C}} = J^{-2/3}\mathbf{C}``. At small strain the isochoric part reduces to
``2\mu\,\text{dev}\left(\mathbf{\varepsilon}\right):\text{dev}\left(\mathbf{\varepsilon}\right)``, so the small-strain shear modulus is ``2\mu``.

The model is isotropic, so for principal stretches ``\lambda_i`` with isochoric parts ``\bar{\lambda}_i = J^{-1/3}\lambda_i`` the
principal Cauchy stresses are

``\mathbf{\sigma}_i = \frac{1}{J}\left[p + \beta_i - \frac{1}{3}\left(\beta_1 + \beta_2 + \beta_3\right)\right]``

where

``p = \frac{\kappa}{2m}\left(J^{2m} - J^{m} - J^{-2m} + J^{-m}\right), \qquad
  \beta_i = \frac{\mu}{n}\left(\bar{\lambda}_i^{4n} - \bar{\lambda}_i^{-4n} - \bar{\lambda}_i^{2n} + \bar{\lambda}_i^{-2n}\right)``

The examples below share the following setup.
```@example seth_hill
using ConstitutiveModels
using Plots

inputs = Dict(
    "density"         => 1.0,
    "Young's modulus" => 1.0,
    "Poisson's ratio" => 0.3,
    "m"               => 2.0,
    "n"               => 1.0
)
model = Hyperelastic(SethHill())
props = initialize_props(model, inputs)
κ, μ, m, n = props[2], props[3], props[4], props[5]

function principal_cauchy_stresses(λ1, λ2, λ3)
    J = λ1 * λ2 * λ3
    β(λ) = (λb = λ / cbrt(J); μ / n * (λb^(4n) - λb^(-4n) - λb^(2n) + λb^(-2n)))
    p = κ / (2m) * (J^(2m) - J^m - J^(-2m) + J^(-m))
    βs = (β(λ1), β(λ2), β(λ3))
    return map(b -> (p + b - sum(βs) / 3) / J, βs)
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
``J = 1`` and the principal stretches ``\lambda``, ``1/\lambda`` and ``1`` act along directions rotated by ``45^\circ``, so with
principal stresses ``\mathbf{\sigma}_a``, ``\mathbf{\sigma}_b`` and ``\mathbf{\sigma}_c``

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_{22} = \frac{1}{2}\left(\mathbf{\sigma}_a + \mathbf{\sigma}_b\right)``

``\mathbf{\sigma}_{33} = \mathbf{\sigma}_c``

``\mathbf{\sigma}_{12} = \frac{1}{2}\left(\mathbf{\sigma}_a - \mathbf{\sigma}_b\right)``

All other components are zero

### Verification
Here is a comparison of an analytic solution to the pure shear strain boundary value problem in displacement control.
```@example seth_hill
function seth_hill_pure_shear_strain()
    motion = PureShearStrain(t -> 1 + 1.25t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ts = map(x -> x.time, out)
    ∇us = map(x -> x.kinematics, out)
    λs = map(t -> 1 + 1.25t, ts)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    σ_ps = principal_cauchy_stresses.(λs, 1 ./ λs, 1.0)
    σ_as, σ_bs, σ_cs = getindex.(σ_ps, 1), getindex.(σ_ps, 2), getindex.(σ_ps, 3)

    σ_11s_an = 0.5 * (σ_as .+ σ_bs)
    σ_33s_an = σ_cs
    σ_12s_an = 0.5 * (σ_as .- σ_bs)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_33s_an, σ_12s_an)
end
seth_hill_pure_shear_strain()
```

## Simple Shear
### Analytic Solution
``J = 1`` and the principal stretches are ``\lambda``, ``1/\lambda`` and ``1`` with

``\lambda = \frac{\gamma}{2} + \sqrt{1 + \frac{\gamma^2}{4}}``

whose in-plane principal directions are rotated by ``\theta`` with ``\tan 2\theta = 2/\gamma``, so

``\mathbf{\sigma}_{11} = \frac{1}{2}\left(\mathbf{\sigma}_a + \mathbf{\sigma}_b\right) + \frac{1}{2}\left(\mathbf{\sigma}_a - \mathbf{\sigma}_b\right)\cos 2\theta``

``\mathbf{\sigma}_{22} = \frac{1}{2}\left(\mathbf{\sigma}_a + \mathbf{\sigma}_b\right) - \frac{1}{2}\left(\mathbf{\sigma}_a - \mathbf{\sigma}_b\right)\cos 2\theta``

``\mathbf{\sigma}_{33} = \mathbf{\sigma}_c``

``\mathbf{\sigma}_{12} = \frac{1}{2}\left(\mathbf{\sigma}_a - \mathbf{\sigma}_b\right)\sin 2\theta``

with ``\cos 2\theta = \gamma / \sqrt{4 + \gamma^2}`` and ``\sin 2\theta = 2 / \sqrt{4 + \gamma^2}``. All other components are zero

### Verification
Here is a comparison of an analytic solution to the simple shear boundary value problem in displacement control.
```@example seth_hill
function seth_hill_simple_shear()
    motion = SimpleShear(t -> t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    γs = map(x -> x[1, 2], ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    λs = γs / 2 .+ sqrt.(1 .+ γs.^2 / 4)
    σ_ps = principal_cauchy_stresses.(λs, 1 ./ λs, 1.0)
    σ_as, σ_bs = getindex.(σ_ps, 1), getindex.(σ_ps, 2)
    c2θs = γs ./ sqrt.(4 .+ γs.^2)
    s2θs = 2 ./ sqrt.(4 .+ γs.^2)

    σ_11s_an = 0.5 * (σ_as .+ σ_bs) .+ 0.5 * (σ_as .- σ_bs) .* c2θs
    σ_22s_an = 0.5 * (σ_as .+ σ_bs) .- 0.5 * (σ_as .- σ_bs) .* c2θs
    σ_12s_an = 0.5 * (σ_as .- σ_bs) .* s2θs

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an, σ_12s_an)
end
seth_hill_simple_shear()
```

## Uniaxial Strain
### Analytic solution
``J = \lambda`` with principal stretches ``\lambda``, ``1`` and ``1``, so

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_1\left(\lambda, 1, 1\right)``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = \mathbf{\sigma}_2\left(\lambda, 1, 1\right)``

All other components are zero.

### Verification
Here is a comparison of an analytic solution to the uniaxial strain boundary value problem in displacement control.
```@example seth_hill
function seth_hill_uniaxial_strain()
    motion = UniaxialStrain(t -> 1 + 3t)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0)

    ∇us = map(x -> x.kinematics, out)
    λs = map(x -> x[1, 1] + 1, ∇us)
    σs = map(x -> x.material_output, out)
    Zs = map(x -> x.state, out)

    σ_ps = principal_cauchy_stresses.(λs, 1.0, 1.0)
    σ_11s_an = getindex.(σ_ps, 1)
    σ_22s_an = getindex.(σ_ps, 2)

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
seth_hill_uniaxial_strain()
```

## Uniaxial Stress
### Analytic solution
With ``\mathbf{F} = \text{diag}\left(\lambda, \lambda_t, \lambda_t\right)``, the lateral stretch ``\lambda_t`` is the root of
``\mathbf{\sigma}_2\left(\lambda, \lambda_t, \lambda_t\right) = 0``, found with a scalar root solve. The axial stress is then

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_1\left(\lambda, \lambda_t, \lambda_t\right)``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = 0``

All other components are zero.

### Verification
Here the model is evaluated at the lateral stretch from the root solve and compared with the analytic solution.
```@example seth_hill
function seth_hill_uniaxial_stress()
    motion = UniaxialStressDisplacementControl(t -> 1 + 1.5t)
    λs = collect(range(1.0, 2.5; length = 101))
    λ_ts = map(λ -> bisect(λt -> principal_cauchy_stresses(λ, λt, λt)[2], 1e-3, 10.), λs)

    ∇us = map((λ, λt) -> ConstitutiveModels.Tensors.Tensor{2, 3, Float64, 9}((λ - 1, 0., 0., 0., λt - 1, 0., 0., 0., λt - 1)), λs, λ_ts)
    σs = map(∇u -> cauchy_stress(model, props, zeros(0), zeros(0), 0.0, ∇u, 0.0), ∇us)
    Zs = map(_ -> zeros(0), ∇us)

    σ_11s_an = map((λ, λt) -> principal_cauchy_stresses(λ, λt, λt)[1], λs, λ_ts)
    σ_22s_an = zeros(length(λs))

    plot(motion, ∇us, σs, Zs, σ_11s_an, σ_22s_an)
end
seth_hill_uniaxial_stress()
```
