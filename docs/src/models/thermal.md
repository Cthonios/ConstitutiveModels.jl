# Thermal
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["models/Thermal.jl"]
```

`Thermal` composes a heat capacity module and a heat conduction module into a rigid heat conductor. Its properties are the
density followed by each module's properties in order, for example `[ρ, θ₀, c, k]` for
`Thermal(ConstitutiveModels.SimpleHeatCapacity(), FouriersLaw())`.

The free energy depends on temperature only, so the model carries no stress. With the simple heat capacity,

``\psi = -\frac{c}{2\theta_0}\left(\theta - \theta_0\right)^2, \qquad
  \eta = -\frac{\partial\psi}{\partial\theta} = \frac{c}{\theta_0}\left(\theta - \theta_0\right), \qquad
  c_v = \theta\frac{\partial\eta}{\partial\theta} = c\frac{\theta}{\theta_0}``

and with Fourier's law the referential heat flux and dissipation are

``\mathbf{Q} = -kJ\mathbf{C}^{-1}\nabla\theta, \qquad
  \mathcal{D} = -\frac{1}{\theta^2}\mathbf{Q}\cdot\nabla\theta \geq 0``

so deformation enters only through the pull-back of the flux. Together these close the heat equation
``c_v\dot{\theta} = -\nabla\cdot\mathbf{Q}``.

## Heating Under Simple Shear
### Analytic solution
With ``\theta`` ramped from ``250`` to ``450`` while the material is sheared, ``c_v = c\theta/\theta_0`` and
``\eta = \frac{c}{\theta_0}\left(\theta - \theta_0\right)`` follow the temperature alone, unaffected by the shear.

### Verification
```@example
using ConstitutiveModels
using Plots

function thermal_heating_under_shear()
    inputs = Dict(
        "density"                => 7.8,
        "reference temperature"  => 300.0,
        "specific heat capacity" => 2.5,
        "thermal conductivity"   => 4.0
    )
    model = Thermal(ConstitutiveModels.SimpleHeatCapacity(), FouriersLaw())
    props = initialize_props(model, inputs)
    _, θ_0, c, _ = props

    motion = SimpleShear(t -> t)
    temperature = t -> 250.0 + 200.0t
    c_vs = simulate_material_point(heat_capacity, model, inputs, motion, 1.0, temperature)
    ηs = simulate_material_point(entropy, model, inputs, motion, 1.0, temperature)
    θs = map(x -> x.temperature, c_vs)

    c_vs_an = c * θs / θ_0
    ηs_an = (c / θ_0) * (θs .- θ_0)

    p1 = plot(θs, c_vs_an; label = "Analytic", xlabel = "θ", ylabel = "c_v")
    scatter!(p1, θs[1:5:end], map(x -> x.material_output, c_vs[1:5:end]); label = "Model")
    p2 = plot(θs, ηs_an; label = "Analytic", xlabel = "θ", ylabel = "η")
    scatter!(p2, θs[1:5:end], map(x -> x.material_output, ηs[1:5:end]); label = "Model")
    plot(p1, p2; layout = (1, 2), size = (800, 300), margin = 4Plots.mm)
end
thermal_heating_under_shear()
```

## Conduction Under Simple Shear
### Analytic solution
``\mathbf{F} = \mathbf{I} + \gamma\,\mathbf{e}_1\otimes\mathbf{e}_2`` gives ``J = 1``, and for ``\nabla\theta = g\,\mathbf{e}_1``

``\mathbf{Q}_1 = -kg\left(1 + \gamma^2\right), \qquad \mathbf{Q}_2 = kg\gamma, \qquad
  \mathcal{D} = \frac{kg^2}{\theta^2}\left(1 + \gamma^2\right)``

### Verification
```@example
using ConstitutiveModels
using Plots

function thermal_conduction_under_shear()
    inputs = Dict(
        "density"                => 7.8,
        "reference temperature"  => 300.0,
        "specific heat capacity" => 2.5,
        "thermal conductivity"   => 4.0
    )
    model = Thermal(ConstitutiveModels.SimpleHeatCapacity(), FouriersLaw())
    props = initialize_props(model, inputs)
    k = props[4]
    θ, g = 300.0, 1.0
    ∇θ = ConstitutiveModels.Tensors.Vec{3, Float64}((g, 0.0, 0.0))
    Z = zeros(0)

    motion = SimpleShear(t -> t)
    ∇us = map(t -> displacement_gradient(motion, t), range(0.0, 1.0; length = 41))
    γs = map(∇u -> ∇u[1, 2], ∇us)
    Qs = map(∇u -> heat_flux(model, props, Z, Z, 0.0, ∇u, θ, ∇θ), ∇us)
    Ds = map(∇u -> dissipation(model, props, Z, Z, 0.0, ∇u, θ, ∇θ), ∇us)

    p1 = plot(γs, -k * g * (1 .+ γs.^2); label = "Analytic Q₁", xlabel = "γ", ylabel = "Q")
    plot!(p1, γs, k * g * γs; label = "Analytic Q₂")
    scatter!(p1, γs[1:4:end], map(Q -> Q[1], Qs[1:4:end]); label = "Model Q₁")
    scatter!(p1, γs[1:4:end], map(Q -> Q[2], Qs[1:4:end]); label = "Model Q₂")
    p2 = plot(γs, k * g^2 / θ^2 * (1 .+ γs.^2); label = "Analytic", xlabel = "γ", ylabel = "D")
    scatter!(p2, γs[1:4:end], Ds[1:4:end]; label = "Model")
    plot(p1, p2; layout = (1, 2), size = (800, 300), margin = 4Plots.mm)
end
thermal_conduction_under_shear()
```
