# Linear thermal expansion
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["ThermalExpansion.jl"]
```

The coupling energy is linear in both the small strain ``\mathbf{\varepsilon}`` and the temperature change,

``\psi = \left(\theta - \theta_0\right)\mathbf{M}:\mathbf{\varepsilon}, \qquad
  \mathbf{\sigma} = \frac{\partial\psi}{\partial\mathbf{\varepsilon}} = \left(\theta - \theta_0\right)\mathbf{M}, \qquad
  \eta = -\frac{\partial\psi}{\partial\theta} = -\mathbf{M}:\mathbf{\varepsilon}``

For isotropy ``\mathbf{M} = \beta\mathbf{I}`` with ``\beta = -3\kappa\alpha``. Added to linear elasticity, the total stress is

``\mathbf{\sigma} = \Lambda\,tr\left(\mathbf{\varepsilon}\right)\mathbf{I} + 2\mu\mathbf{\varepsilon} - 3\kappa\alpha\left(\theta - \theta_0\right)\mathbf{I}``

which vanishes for the free thermal strain ``\mathbf{\varepsilon} = \alpha\left(\theta - \theta_0\right)\mathbf{I}``: ``\alpha`` is the
linear coefficient of thermal expansion. The examples below combine this module with `LinearElasticity`.

## Constrained Heating
### Analytic solution
With ``\mathbf{\varepsilon} = \mathbf{0}``, heating builds a compressive hydrostatic stress

``\mathbf{\sigma}_{11} = \mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = -3\kappa\alpha\left(\theta - \theta_0\right)``

while for the free thermal strain every component is zero.

### Verification
```@example
using ConstitutiveModels
using Plots

function linear_thermal_expansion_constrained_heating()
    inputs = Dict(
        "Young's modulus"                  => 200e3,
        "Poisson's ratio"                  => 0.3,
        "coefficient of thermal expansion" => 1.2e-5,
        "reference temperature"            => 293.0
    )
    thermal = LinearThermalExpansion(Isotropy{2}())
    elastic = LinearElasticity()
    props_th = initialize_props(thermal, inputs)
    props_el = initialize_props(elastic, inputs)
    θ_0, α = props_th[1], inputs["coefficient of thermal expansion"]
    κ = ElasticConstants(inputs).κ
    σ(ε, θ) = cauchy_stress(elastic, props_el, ε, θ) + cauchy_stress(thermal, props_th, ε, θ)

    I = one(linear_strain(UniaxialStrain(t -> 1 + t), 0.0))
    θs = collect(range(θ_0, θ_0 + 200.0; length = 41))
    σ_constrained = map(θ -> σ(zero(I), θ)[1, 1], θs)
    σ_free = map(θ -> σ(α * (θ - θ_0) * I, θ)[1, 1], θs)
    σ_constrained_an = -3κ * α * (θs .- θ_0)

    plot(θs, σ_constrained_an; label = "Analytic, constrained", xlabel = "θ", ylabel = "σ₁₁")
    scatter!(θs[1:4:end], σ_constrained[1:4:end]; label = "Model, constrained")
    hline!([0.0]; label = "Analytic, free", linestyle = :dash)
    scatter!(θs[1:4:end], σ_free[1:4:end]; label = "Model, free")
end
linear_thermal_expansion_constrained_heating()
```

## Uniaxial Strain at Elevated Temperature
### Analytic solution
With ``\mathbf{\varepsilon} = \varepsilon\,\mathbf{e}_1\otimes\mathbf{e}_1`` held at ``\theta = \theta_0 + \Delta\theta``,

``\mathbf{\sigma}_{11} = \left(\Lambda + 2\mu\right)\varepsilon - 3\kappa\alpha\Delta\theta``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = \Lambda\varepsilon - 3\kappa\alpha\Delta\theta``

so the axial stress is zero at ``\varepsilon = 3\kappa\alpha\Delta\theta / \left(\Lambda + 2\mu\right)``, which is less than the free
expansion ``3\alpha\Delta\theta`` because the lateral directions are held fixed. The entropy is ``\eta = 3\kappa\alpha\varepsilon``.

### Verification
```@example
using ConstitutiveModels
using Plots

function linear_thermal_expansion_uniaxial_strain()
    inputs = Dict(
        "Young's modulus"                  => 200e3,
        "Poisson's ratio"                  => 0.3,
        "coefficient of thermal expansion" => 1.2e-5,
        "reference temperature"            => 293.0
    )
    thermal = LinearThermalExpansion(Isotropy{2}())
    elastic = LinearElasticity()
    props_th = initialize_props(thermal, inputs)
    props_el = initialize_props(elastic, inputs)
    θ_0, α = props_th[1], inputs["coefficient of thermal expansion"]
    Λ, μ = props_el
    κ = ElasticConstants(inputs).κ
    Δθ = 100.0

    motion = UniaxialStrain(t -> 1 + 0.005t)
    ts = collect(range(0.0, 1.0; length = 41))
    εs = map(t -> linear_strain(motion, t), ts)
    σs = map(ε -> cauchy_stress(elastic, props_el, ε, θ_0 + Δθ) + cauchy_stress(thermal, props_th, ε, θ_0 + Δθ), εs)
    ε_11s = map(ε -> ε[1, 1], εs)

    σ_11s_an = (Λ + 2μ) * ε_11s .- 3κ * α * Δθ
    σ_22s_an = Λ * ε_11s .- 3κ * α * Δθ

    plot(ε_11s, σ_11s_an; label = "Analytic σ₁₁", xlabel = "ε₁₁", ylabel = "σ")
    plot!(ε_11s, σ_22s_an; label = "Analytic σ₂₂")
    scatter!(ε_11s[1:4:end], map(σ -> σ[1, 1], σs[1:4:end]); label = "Model σ₁₁")
    scatter!(ε_11s[1:4:end], map(σ -> σ[2, 2], σs[1:4:end]); label = "Model σ₂₂")
end
linear_thermal_expansion_uniaxial_strain()
```
