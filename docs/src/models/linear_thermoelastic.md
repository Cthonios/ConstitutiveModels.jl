# Linear thermoelastic
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["LinearThermoelastic.jl"]
```

`LinearThermoelastic` composes linear elasticity, the simple heat capacity, Fourier's law and linear thermal expansion. Its
properties are the density followed by each module's properties,
`[ρ, θ₀, c, k, θ₀, β, Λ, μ]`, all built from the inputs `"density"`, `"reference temperature"`, `"specific heat capacity"`,
`"thermal conductivity"`, `"coefficient of thermal expansion"` and two elastic constants. The reference temperature appears
twice because the heat capacity and thermal expansion modules each store it.

The free energy is the sum of the module energies, with ``\beta = -3\kappa\alpha``,

``\psi = \frac{1}{2}\Lambda\,tr\left(\mathbf{\varepsilon}\right)^2 + \mu\mathbf{\varepsilon}:\mathbf{\varepsilon}
       - \frac{c}{2\theta_0}\left(\theta - \theta_0\right)^2 + \beta\left(\theta - \theta_0\right)tr\left(\mathbf{\varepsilon}\right)``

which gives

``\mathbf{\sigma} = \frac{\partial\psi}{\partial\mathbf{\varepsilon}} = \Lambda\,tr\left(\mathbf{\varepsilon}\right)\mathbf{I} + 2\mu\mathbf{\varepsilon} + \beta\left(\theta - \theta_0\right)\mathbf{I}``

``\eta = -\frac{\partial\psi}{\partial\theta} = \frac{c}{\theta_0}\left(\theta - \theta_0\right) - \beta\,tr\left(\mathbf{\varepsilon}\right), \qquad
  c_v = \theta\frac{\partial\eta}{\partial\theta} = c\frac{\theta}{\theta_0}``

``\mathbf{q} = -k\nabla\theta, \qquad \mathcal{D} = \frac{k}{\theta^2}\nabla\theta\cdot\nabla\theta``

The stress vanishes for the free thermal strain ``\mathbf{\varepsilon} = \alpha\left(\theta - \theta_0\right)\mathbf{I}``.

## Constrained Heating
### Analytic solution
With the strain held at zero and the temperature raised,

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = -3\kappa\alpha\left(\theta - \theta_0\right)``

### Verification
```@example
using ConstitutiveModels
using Plots

function linear_thermoelastic_constrained_heating()
    inputs = Dict(
        "density"                          => 7.8,
        "Young's modulus"                  => 200e3,
        "Poisson's ratio"                  => 0.3,
        "coefficient of thermal expansion" => 1.2e-5,
        "reference temperature"            => 300.0,
        "specific heat capacity"           => 3.6,
        "thermal conductivity"             => 45.0
    )
    model = LinearThermoelastic()
    κ, α, θ_0 = ElasticConstants(inputs).κ, 1.2e-5, 300.0

    motion = UniaxialStrain(t -> 1.0)
    out = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0, t -> θ_0 + 200.0t)
    θs = map(x -> x.temperature, out)
    σs = map(x -> x.material_output, out)

    plot(θs, -3κ * α * (θs .- θ_0); label = "Analytic", xlabel = "θ", ylabel = "σ")
    scatter!(θs[1:5:end], map(σ -> σ[1, 1], σs[1:5:end]); label = "Model σ₁₁")
    scatter!(θs[3:5:end], map(σ -> σ[2, 2], σs[3:5:end]); label = "Model σ₂₂", marker = :diamond)
end
linear_thermoelastic_constrained_heating()
```

## Isothermal and Adiabatic Uniaxial Strain
### Analytic solution
For ``\mathbf{\varepsilon} = \varepsilon\,\mathbf{e}_1\otimes\mathbf{e}_1`` at fixed ``\theta = \theta_0`` the response is that of
linear elasticity, ``\mathbf{\sigma}_{11} = \left(\Lambda + 2\mu\right)\varepsilon`` and ``\mathbf{\sigma}_{22} = \Lambda\varepsilon``.

A fast deformation exchanges no heat, so the entropy stays at its reference value ``\eta = 0``. That fixes the temperature,

``\theta - \theta_0 = \frac{\theta_0\beta}{c}\varepsilon``

and since ``\beta < 0`` the material cools in tension and heats in compression (the thermoelastic, or Kelvin, effect).
Substituting into the stress stiffens the response,

``\mathbf{\sigma}_{11} = \left(\Lambda + 2\mu + \frac{\theta_0\beta^2}{c}\right)\varepsilon, \qquad
  \mathbf{\sigma}_{22} = \left(\Lambda + \frac{\theta_0\beta^2}{c}\right)\varepsilon``

### Verification
The adiabatic run drives the temperature from the formula above. The model's entropy along that path, reported in the title of
the middle panel, stays at zero to rounding, which confirms the formula.
```@example
using ConstitutiveModels
using Plots

function linear_thermoelastic_uniaxial_strain()
    inputs = Dict(
        "density"                          => 7.8,
        "Young's modulus"                  => 200e3,
        "Poisson's ratio"                  => 0.3,
        "coefficient of thermal expansion" => 1.2e-5,
        "reference temperature"            => 300.0,
        "specific heat capacity"           => 3.6,
        "thermal conductivity"             => 45.0
    )
    model = LinearThermoelastic()
    props = initialize_props(model, inputs)
    θ_0, c, β, Λ, μ = props[2], props[3], props[6], props[7], props[8]

    motion = UniaxialStrain(t -> 1 - 0.005 + 0.01t)
    ε_of_t = t -> -0.005 + 0.01t
    θ_ad = t -> θ_0 + θ_0 * β * ε_of_t(t) / c

    iso = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0, t -> θ_0)
    ad = simulate_material_point(cauchy_stress, model, inputs, motion, 1.0, θ_ad)
    ad_η = simulate_material_point(entropy, model, inputs, motion, 1.0, θ_ad)
    max_η = maximum(x -> abs(x.material_output), ad_η)

    εs = map(x -> x.kinematics[1, 1], iso)
    θs = map(x -> x.temperature, ad)
    Δ = θ_0 * β^2 / c

    p1 = plot(εs, (Λ + 2μ) * εs; label = "Analytic, isothermal", xlabel = "ε₁₁", ylabel = "σ₁₁")
    plot!(p1, εs, (Λ + 2μ + Δ) * εs; label = "Analytic, adiabatic")
    scatter!(p1, εs[1:10:end], map(x -> x.material_output[1, 1], iso[1:10:end]); label = "Model, isothermal")
    scatter!(p1, εs[6:10:end], map(x -> x.material_output[1, 1], ad[6:10:end]); label = "Model, adiabatic")
    p2 = plot(εs, θ_0 .+ θ_0 * β * εs / c; label = "Analytic", xlabel = "ε₁₁", ylabel = "θ, adiabatic",
              title = "max |η| = $(round(max_η; sigdigits = 2))", titlefontsize = 9)
    p3 = plot(εs, map((a, i) -> a.material_output[1, 1] - i.material_output[1, 1], ad, iso);
              label = "Model", xlabel = "ε₁₁", ylabel = "σ₁₁ adiabatic − isothermal")
    plot!(p3, εs, Δ * εs; label = "Analytic", linestyle = :dash)
    plot(p1, p2, p3; layout = (1, 3), size = (1000, 320), margin = 5Plots.mm)
end
linear_thermoelastic_uniaxial_strain()
```
