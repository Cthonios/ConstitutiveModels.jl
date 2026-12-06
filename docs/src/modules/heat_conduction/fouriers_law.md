# Fourier's law
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["HeatConduction.jl"]
```

In the current configuration the heat flux is ``\mathbf{q} = -\mathbf{k}\nabla_x\theta``. The temperature gradient passed to
`heat_flux` is referential, ``\nabla\theta = \mathbf{F}^T\nabla_x\theta``, and the flux returned is its Piola pull-back
``\mathbf{Q} = J\mathbf{F}^{-1}\mathbf{q}``, so

``\mathbf{Q} = -J\mathbf{F}^{-1}\mathbf{k}\mathbf{F}^{-T}\nabla\theta = -kJ\mathbf{C}^{-1}\nabla\theta``

for an isotropic conductivity ``\mathbf{k} = k\mathbf{I}``. The dissipation per reference volume is

``\mathcal{D} = -\frac{1}{\theta^2}\mathbf{Q}\cdot\nabla\theta = \frac{kJ}{\theta^2}\nabla\theta\cdot\mathbf{C}^{-1}\nabla\theta \geq 0``

which is non-negative for any deformation, as the second law requires. ``\mathbf{Q}`` depends on ``\mathbf{F}`` only through
``\mathbf{C}``, so it is unchanged by rigid rotations. Given a small strain ``\mathbf{\varepsilon}`` instead of a displacement
gradient, the configurations are not distinguished, and ``\mathbf{q} = -\mathbf{k}\nabla\theta``.

## Uniaxial Strain
### Analytic Solution
``\mathbf{F} = \text{diag}\left(\lambda, 1, 1\right)``, so ``J = \lambda`` and ``\mathbf{C}^{-1} = \text{diag}\left(\lambda^{-2}, 1, 1\right)``.
For ``\nabla\theta = \left(g_1, g_2, 0\right)``,

``\mathbf{Q}_1 = -\frac{k}{\lambda}g_1``

``\mathbf{Q}_2 = -k\lambda g_2``

``\mathcal{D} = \frac{k}{\theta^2}\left(\frac{g_1^2}{\lambda} + \lambda g_2^2\right)``

Stretching thins the material along the gradient, which lowers the conductance per reference area in that direction and raises it
across.

### Verification
```@example
using ConstitutiveModels
using Plots

function fouriers_law_uniaxial_strain()
    model = FouriersLaw()
    props = initialize_props(model, Dict("thermal conductivity" => 2.0))
    k = props[1]
    θ = 300.0
    g_1, g_2 = 1.0, 0.5
    ∇θ = ConstitutiveModels.Tensors.Vec{3, Float64}((g_1, g_2, 0.0))

    motion = UniaxialStrain(t -> 1 + 3t)
    ts = collect(range(0.0, 1.0; length = 41))
    λs = 1 .+ 3ts
    ∇us = map(t -> displacement_gradient(motion, t), ts)
    Qs = map(∇u -> heat_flux(model, props, ∇u, θ, ∇θ), ∇us)
    Ds = map(∇u -> dissipation(model, props, ∇u, θ, ∇θ), ∇us)

    Q_1s_an = -k * g_1 ./ λs
    Q_2s_an = -k * g_2 * λs
    Ds_an = k / θ^2 * (g_1^2 ./ λs .+ λs * g_2^2)

    p1 = plot(λs, Q_1s_an; label = "Analytic Q₁", xlabel = "λ", ylabel = "Q")
    plot!(p1, λs, Q_2s_an; label = "Analytic Q₂")
    scatter!(p1, λs[1:4:end], map(Q -> Q[1], Qs[1:4:end]); label = "Model Q₁")
    scatter!(p1, λs[1:4:end], map(Q -> Q[2], Qs[1:4:end]); label = "Model Q₂")
    p2 = plot(λs, Ds_an; label = "Analytic", xlabel = "λ", ylabel = "D")
    scatter!(p2, λs[1:4:end], Ds[1:4:end]; label = "Model")
    plot(p1, p2; layout = (1, 2), size = (800, 300), margin = 4Plots.mm)
end
fouriers_law_uniaxial_strain()
```

## Simple Shear
### Analytic Solution
``\mathbf{F} = \mathbf{I} + \gamma\,\mathbf{e}_1\otimes\mathbf{e}_2``, so ``J = 1`` and
``\mathbf{C}^{-1} = \mathbf{I} + \gamma^2\,\mathbf{e}_1\otimes\mathbf{e}_1 - \gamma\left(\mathbf{e}_1\otimes\mathbf{e}_2 + \mathbf{e}_2\otimes\mathbf{e}_1\right)``.
For ``\nabla\theta = g\,\mathbf{e}_1``,

``\mathbf{Q}_1 = -kg\left(1 + \gamma^2\right)``

``\mathbf{Q}_2 = kg\gamma``

``\mathcal{D} = \frac{kg^2}{\theta^2}\left(1 + \gamma^2\right)``

Shear turns a gradient along ``\mathbf{e}_1`` into a flux with a component along ``\mathbf{e}_2``.

### Verification
```@example
using ConstitutiveModels
using Plots

function fouriers_law_simple_shear()
    model = FouriersLaw()
    props = initialize_props(model, Dict("thermal conductivity" => 2.0))
    k = props[1]
    θ = 300.0
    g = 1.0
    ∇θ = ConstitutiveModels.Tensors.Vec{3, Float64}((g, 0.0, 0.0))

    motion = SimpleShear(t -> t)
    ts = collect(range(0.0, 1.0; length = 41))
    ∇us = map(t -> displacement_gradient(motion, t), ts)
    γs = map(∇u -> ∇u[1, 2], ∇us)
    Qs = map(∇u -> heat_flux(model, props, ∇u, θ, ∇θ), ∇us)
    Ds = map(∇u -> dissipation(model, props, ∇u, θ, ∇θ), ∇us)

    Q_1s_an = -k * g * (1 .+ γs.^2)
    Q_2s_an = k * g * γs
    Ds_an = k * g^2 / θ^2 * (1 .+ γs.^2)

    p1 = plot(γs, Q_1s_an; label = "Analytic Q₁", xlabel = "γ", ylabel = "Q")
    plot!(p1, γs, Q_2s_an; label = "Analytic Q₂")
    scatter!(p1, γs[1:4:end], map(Q -> Q[1], Qs[1:4:end]); label = "Model Q₁")
    scatter!(p1, γs[1:4:end], map(Q -> Q[2], Qs[1:4:end]); label = "Model Q₂")
    p2 = plot(γs, Ds_an; label = "Analytic", xlabel = "γ", ylabel = "D")
    scatter!(p2, γs[1:4:end], Ds[1:4:end]; label = "Model")
    plot(p1, p2; layout = (1, 2), size = (800, 300), margin = 4Plots.mm)
end
fouriers_law_simple_shear()
```
