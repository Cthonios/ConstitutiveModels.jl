# Simple heat capacity
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["HeatCapacity.jl"]
```

With reference temperature ``\theta_0`` and specific heat capacity ``c``, the free energy, entropy and heat capacity are

``\psi = -\frac{c}{2\theta_0}\left(\theta - \theta_0\right)^2``

``\eta = -\frac{\partial\psi}{\partial\theta} = \frac{c}{\theta_0}\left(\theta - \theta_0\right)``

``c_v = \theta\frac{\partial\eta}{\partial\theta} = -\theta\frac{\partial^2\psi}{\partial\theta^2} = c\frac{\theta}{\theta_0}``

so ``c_v = c`` at ``\theta = \theta_0``. The free energy is concave in ``\theta``, which makes ``c_v > 0`` and the model
thermally stable. None of these depend on the deformation, and the dissipation is zero.

## Verification
Here the model is compared with the closed forms over a range of temperatures.
```@example
using ConstitutiveModels
using Plots

function simple_heat_capacity()
    model = ConstitutiveModels.SimpleHeatCapacity()
    inputs = Dict(
        "reference temperature"  => 300.0,
        "specific heat capacity" => 2.5
    )
    props = initialize_props(model, inputs)
    θ_0, c = props
    ∇u = displacement_gradient(UniaxialStrain(t -> 1 + t), 0.0)

    θs = collect(range(200.0, 400.0; length = 41))
    ψs = map(θ -> helmholtz_free_energy(model, props, ∇u, θ), θs)
    ηs = map(θ -> entropy(model, props, ∇u, θ), θs)
    c_vs = map(θ -> heat_capacity(model, props, ∇u, θ), θs)

    ψs_an = -(c / (2θ_0)) * (θs .- θ_0).^2
    ηs_an = (c / θ_0) * (θs .- θ_0)
    c_vs_an = c * θs / θ_0

    p1 = plot(θs, ψs_an; label = "Analytic", xlabel = "θ", ylabel = "ψ")
    scatter!(p1, θs[1:4:end], ψs[1:4:end]; label = "Model")
    p2 = plot(θs, ηs_an; label = "Analytic", xlabel = "θ", ylabel = "η")
    scatter!(p2, θs[1:4:end], ηs[1:4:end]; label = "Model")
    p3 = plot(θs, c_vs_an; label = "Analytic", xlabel = "θ", ylabel = "c_v")
    scatter!(p3, θs[1:4:end], c_vs[1:4:end]; label = "Model")
    plot(p1, p2, p3; layout = (1, 3), size = (900, 300), margin = 4Plots.mm)
end
simple_heat_capacity()
```
