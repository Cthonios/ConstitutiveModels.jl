# FeFv
```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["FeFv.jl"]
```

`FeFv` is a finite-deformation viscoelastic model with an equilibrium hyperelastic branch in parallel with ``N`` Maxwell
(Prony) branches. It follows the `HyperViscoelastic` (one branch) and `MultiBranchHyperViscoelastic` (three branches) models of
OptiMiSM, whose energy, stress, tangent and state update it reproduces to rounding (see `test/models/TestFeFv.jl`).

`FeFv()` has one branch and `FeFv(N)` has ``N``. The equilibrium branch defaults to `NeoHookean()`. Any other hyperelastic
module can be passed instead, for example `FeFv(Hencky())` or `FeFv(Hencky(), 3)`. The properties are
`[ρ, eq props..., G_1, τ_1, ..., G_N, τ_N]`, built from the inputs `"density"`, the equilibrium module's inputs and
`"G neq b"` and `"relaxation time b"` for each branch ``b = 1, ..., N``. With one branch the inputs are `"G neq"` and
`"relaxation time"`. The state is ``\mathbf{F}^v_1, ..., \mathbf{F}^v_N``, each stored column-major.

## Formulation
The branches are uncoupled: each one has its own viscous state and runs the algorithm below with its own ``G_b`` and
``\tau_b``. The energy, stress and tangent are the equilibrium values plus the sum over branches. The steps are written
for a single branch, with modulus ``G_{neq}`` and relaxation time ``\tau``.

The deformation gradient of a Maxwell branch splits multiplicatively into elastic and viscous parts,

``\mathbf{F} = \mathbf{F}^e\mathbf{F}^v, \qquad \mathbf{E}^e = \frac{1}{2}\ln\left(\mathbf{F}^{eT}\mathbf{F}^e\right)``

The branch stores the energy ``G_{neq}\,dev\,\mathbf{E}^e : dev\,\mathbf{E}^e`` and flows with
``\mathbf{D}^v = dev\,\mathbf{E}^e / \tau``, with viscosity ``\eta = G_{neq}\tau``. Given ``\mathbf{F}^v_n`` and
``\mathbf{F}_{n+1}``, a step proceeds as follows.

**1. Trial state.** The elastic strain is first computed with the viscous state frozen,

``\mathbf{F}^e_{tr} = \mathbf{F}\mathbf{F}^{v,-1}_n, \qquad
  \mathbf{E}^e_{tr} = \frac{1}{2}\ln\left(\mathbf{F}^{eT}_{tr}\mathbf{F}^e_{tr}\right)``

**2. Return map.** Backward Euler on the logarithmic strain evaluates the flow rule at the end of the step,

``\mathbf{D}^v = \frac{dev\,\mathbf{E}^e_{tr}}{\tau + \Delta t}, \qquad \Delta\mathbf{E}^v = \Delta t\,\mathbf{D}^v
  = \beta\,dev\,\mathbf{E}^e_{tr}, \qquad \mathbf{E}^e = \mathbf{E}^e_{tr} - \Delta\mathbf{E}^v, \qquad
  \beta = \frac{\Delta t}{\tau + \Delta t}``

so that ``\mathbf{D}^v = dev\,\mathbf{E}^e / \tau``.

**3. State update.** An exponential map keeps ``\det\mathbf{F}^v = 1``,

``\mathbf{F}^v_{n+1} = \exp\left(\Delta\mathbf{E}^v\right)\mathbf{F}^v_n``

**4. Incremental potential.** `helmholtz_free_energy` returns

``W = W_{eq}\left(\mathbf{F}\right) + G_{neq}\left\|dev\,\mathbf{E}^e\right\|^2 + \Delta t\,\eta\left\|\mathbf{D}^v\right\|^2``

The increment of step 2 is the minimizer of ``W`` over ``\Delta\mathbf{E}^v``.

**5. Stress.** Because ``\Delta\mathbf{E}^v`` makes ``W`` stationary, the stress conjugate to the trial strain is

``\mathbf{T} = \frac{\partial W}{\partial\mathbf{E}^e_{tr}} = 2G_{neq}\,dev\,\mathbf{E}^e``

``\mathbf{T}`` is coaxial with ``\mathbf{C}^e_{tr}``, so its second Piola-Kirchhoff stress is
``\mathbf{S}^e = \mathbf{C}^{e,-1}_{tr}\mathbf{T}``. Pulling it back through ``\mathbf{F}^v_n`` gives

``\mathbf{P} = \mathbf{P}_{eq} + \mathbf{F}^e_{tr}\mathbf{S}^e\mathbf{F}^{v,-T}_n``

**6. Consistent algorithmic tangent.** Differentiating ``\mathbf{T}`` through the return map, with
``\partial\mathbf{E}^e / \partial\mathbf{E}^e_{tr} = \mathbb{I} - \beta\,\mathbb{I}_{dev}``, gives the algorithmic modulus

``\mathbb{D} = \frac{d\mathbf{T}}{d\mathbf{E}^e_{tr}} = 2G_{neq}\,\mathbb{I}_{dev} : \left(\mathbb{I} - \beta\,\mathbb{I}_{dev}\right)
  = 2G_{neq}\left(1 - \beta\right)\mathbb{I}_{dev}``

The tangent ``\mathbb{A}^e`` at ``\mathbf{F}^e_{tr}`` comes from ``\mathbf{T}`` and ``\mathbb{D}`` through the derivative of
``\frac{1}{2}\ln\mathbf{C}``, which is the same log-strain kernel the `Hencky` module uses. It is then pulled back,

``\mathbb{A}_{iLjM} = \mathbb{A}^{eq}_{iLjM} + \mathbb{A}^e_{iNjQ}F^{v,-1}_{LN}F^{v,-1}_{MQ}``

This is the exact derivative of the stress returned by the algorithm. The tests compare it against the Hessian of OptiMiSM's
incremental potential computed by JAX, with one and with three branches.

**Several branches.** Summing the branch contributions gives

``W = W_{eq} + \sum_{b=1}^N W_b, \qquad \mathbf{P} = \mathbf{P}_{eq} + \sum_{b=1}^N \mathbf{P}_b, \qquad
  \mathbb{A} = \mathbb{A}^{eq} + \sum_{b=1}^N \mathbb{A}_b``

Branches that share a relaxation time act as one branch whose modulus is the sum of theirs.

`p_wave_modulus` returns the instantaneous (glassy) value ``\kappa + \frac{4}{3}\left(\mu + \sum_b G_b\right)``, which
bounds the wave speed for any time step.

## Uniaxial Strain at Constant Log Strain Rate
### Analytic solution
With ``\mathbf{F} = diag\left(\lambda, 1, 1\right)`` every tensor stays diagonal, so the logarithmic strains add,
``\mathbf{E}^e = \mathbf{E} - \mathbf{E}^v``. Let ``q = dev\,\mathbf{E}^e_{11}``, so that
``dev\,\mathbf{E}^e = q\,diag\left(1, -\frac{1}{2}, -\frac{1}{2}\right)``. For ``\ln\lambda = \dot{\varepsilon}t`` the flow
rule becomes ``\dot{q} = \frac{2}{3}\dot{\varepsilon} - q/\tau``, whose solution is

``q = \frac{2}{3}\dot{\varepsilon}\tau\left(1 - e^{-t/\tau}\right)``

The Cauchy stress is the equilibrium Neo-Hookean response (see the NeoHookean page) plus the Maxwell branch,

``\mathbf{\sigma}_{11} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) + \frac{2}{3}\mu\left(\lambda^2 - 1\right)\lambda^{-5/3}
  + \frac{2G_{neq}q}{\lambda}``

``\mathbf{\sigma}_{22} = \mathbf{\sigma}_{33} = \frac{1}{2}\kappa\left(\lambda - \frac{1}{\lambda}\right) - \frac{1}{3}\mu\left(\lambda^2 - 1\right)\lambda^{-5/3}
  - \frac{G_{neq}q}{\lambda}``

The bulk term cancels in the stress difference, which isolates the shear response,

``\mathbf{\sigma}_{11} - \mathbf{\sigma}_{22} = \mu\left(\lambda^2 - 1\right)\lambda^{-5/3} + \frac{3G_{neq}q}{\lambda}``

The model integrates the ODE by backward Euler, so it matches the analytic solution to first order in ``\Delta t/\tau``. The
viscous branch stiffens the response as the rate goes up.

### Verification
```@example
using ConstitutiveModels
using Plots

function fe_fv_uniaxial_strain()
    inputs = Dict(
        "density"         => 1.0,
        "bulk modulus"    => 100.0,
        "shear modulus"   => 1.0,
        "G neq"           => 5.0,
        "relaxation time" => 10.0
    )
    model = FeFv()
    props = initialize_props(model, inputs)
    κ, μ, G_neq, τ = props[2], props[3], props[4], props[5]

    p = plot(xlabel = "ln λ", ylabel = "σ₁₁ − σ₂₂", legend = :topleft)
    for ε̇ in (0.01, 0.1, 1.0)
        T = 0.5 / ε̇
        out = simulate_material_point(
            cauchy_stress, model, inputs, UniaxialStrain(t -> exp(ε̇ * t)), T; num_steps = 201
        )
        ts = map(x -> x.time, out)
        λs = map(x -> 1 + x.kinematics[1, 1], out)
        σs = map(x -> x.material_output, out)

        q = @. (2 / 3) * ε̇ * τ * (1 - exp(-ts / τ))
        σ_11_an = @. 0.5κ * (λs - 1 / λs) + (2 / 3) * μ * (λs^2 - 1) * λs^(-5 / 3) + 2G_neq * q / λs
        σ_22_an = @. 0.5κ * (λs - 1 / λs) - (1 / 3) * μ * (λs^2 - 1) * λs^(-5 / 3) - G_neq * q / λs

        plot!(p, log.(λs), σ_11_an - σ_22_an; label = "Analytic, ε̇ = $ε̇")
        scatter!(p, log.(λs[1:10:end]), map(σ -> σ[1, 1] - σ[2, 2], σs[1:10:end]); label = "Model, ε̇ = $ε̇")
    end
    p
end
fe_fv_uniaxial_strain()
```

## Stress Relaxation
### Analytic solution
Ramp ``\ln\lambda = \dot{\varepsilon}t`` up to ``t_1`` and hold it afterwards. During the hold the driving strain is fixed,
so the Maxwell branch relaxes exponentially while the equilibrium stress stays constant,

``q\left(t\right) = \frac{2}{3}\dot{\varepsilon}\tau\left(1 - e^{-t_1/\tau}\right)e^{-\left(t - t_1\right)/\tau}, \qquad t > t_1``

with the stresses given by the same expressions as above at ``\lambda = \lambda\left(t_1\right)``. As
``t \rightarrow \infty`` the stress difference tends to the equilibrium Neo-Hookean value
``\mu\left(\lambda^2 - 1\right)\lambda^{-5/3}``.

### Verification
```@example
using ConstitutiveModels
using Plots

function fe_fv_stress_relaxation()
    inputs = Dict(
        "density"         => 1.0,
        "bulk modulus"    => 100.0,
        "shear modulus"   => 1.0,
        "G neq"           => 5.0,
        "relaxation time" => 10.0
    )
    model = FeFv()
    props = initialize_props(model, inputs)
    μ, G_neq, τ = props[3], props[4], props[5]

    ε̇, t_1, T = 0.05, 5.0, 60.0
    lnλ = t -> ε̇ * min(t, t_1)
    out = simulate_material_point(
        cauchy_stress, model, inputs, UniaxialStrain(t -> exp(lnλ(t))), T; num_steps = 601
    )
    ts = map(x -> x.time, out)
    σs = map(x -> x.material_output, out)

    λs = exp.(lnλ.(ts))
    q = map(t -> t ≤ t_1 ? (2 / 3) * ε̇ * τ * (1 - exp(-t / τ)) :
                           (2 / 3) * ε̇ * τ * (1 - exp(-t_1 / τ)) * exp(-(t - t_1) / τ), ts)
    s_eq = @. μ * (λs^2 - 1) * λs^(-5 / 3)
    s_an = @. s_eq + 3G_neq * q / λs

    plot(ts, s_an; label = "Analytic", xlabel = "t", ylabel = "σ₁₁ − σ₂₂")
    plot!(ts, s_eq; label = "Equilibrium", linestyle = :dash)
    scatter!(ts[1:20:end], map(σ -> σ[1, 1] - σ[2, 2], σs[1:20:end]); label = "Model")
end
fe_fv_stress_relaxation()
```

## Multiple Prony Branches: Uniaxial Strain at Constant Log Strain Rate
### Analytic solution
The branches are uncoupled, so each follows the single-branch solution with its own modulus and relaxation time. For
``\ln\lambda = \dot{\varepsilon}t``,

``q_b = \frac{2}{3}\dot{\varepsilon}\tau_b\left(1 - e^{-t/\tau_b}\right)``

``\mathbf{\sigma}_{11} - \mathbf{\sigma}_{22} = \mu\left(\lambda^2 - 1\right)\lambda^{-5/3} + \frac{3}{\lambda}\sum_{b=1}^N G_bq_b``

A branch with ``\tau_b \ll t`` has reached its steady value ``q_b \approx \frac{2}{3}\dot{\varepsilon}\tau_b``, which grows
with the rate. A branch with ``\tau_b \gg t`` still responds almost elastically, ``q_b \approx \frac{2}{3}\ln\lambda``,
whatever the rate. As the rate goes up, more branches fall into the second group, so a spread of relaxation times spreads the
rate sensitivity over as many decades of strain rate.

### Verification
Three branches with relaxation times a decade apart, loaded to the same strain at rates a decade apart. The left panel compares
the stress difference with the analytic solution. The right panel shows the contribution ``3G_bq_b/\lambda`` of each branch
at the middle rate, where the fast branch has saturated and the slow one is still stiffening.
```@example
using ConstitutiveModels
using Plots

function fe_fv_prony_uniaxial_strain()
    inputs = Dict(
        "density"           => 1.0,
        "bulk modulus"      => 100.0,
        "shear modulus"     => 1.0,
        "G neq 1"           => 3.0,
        "relaxation time 1" => 0.1,
        "G neq 2"           => 2.0,
        "relaxation time 2" => 1.0,
        "G neq 3"           => 1.0,
        "relaxation time 3" => 10.0
    )
    model = FeFv(3)
    props = initialize_props(model, inputs)
    μ, Gs, τs = props[3], props[4:2:end], props[5:2:end]

    p1 = plot(xlabel = "ln λ", ylabel = "σ₁₁ − σ₂₂", legend = :topleft, legendfontsize = 6)
    p2 = plot(xlabel = "ln λ", ylabel = "3 G_b q_b / λ, ε̇ = 0.1", legend = :topleft, legendfontsize = 6)
    for ε̇ in (0.01, 0.1, 1.0)
        T = 0.5 / ε̇
        out = simulate_material_point(
            cauchy_stress, model, inputs, UniaxialStrain(t -> exp(ε̇ * t)), T; num_steps = 501
        )
        ts = map(x -> x.time, out)
        λs = map(x -> 1 + x.kinematics[1, 1], out)
        σs = map(x -> x.material_output, out)

        branches = [@. 3 * G * (2 / 3) * ε̇ * τ * (1 - exp(-ts / τ)) / λs for (G, τ) in zip(Gs, τs)]
        s_an = @. μ * (λs^2 - 1) * λs^(-5 / 3) + $(sum(branches))

        plot!(p1, log.(λs), s_an; label = "Analytic, ε̇ = $ε̇")
        scatter!(p1, log.(λs[1:25:end]), map(σ -> σ[1, 1] - σ[2, 2], σs[1:25:end]); label = "Model, ε̇ = $ε̇")
        if ε̇ == 0.1
            for b in 1:3
                plot!(p2, log.(λs), branches[b]; label = "τ = $(τs[b])")
            end
        end
    end
    λs = exp.(range(0, 0.5; length = 101))
    plot!(p1, log.(λs), @. μ * (λs^2 - 1) * λs^(-5 / 3); label = "Equilibrium", linestyle = :dash, color = :black)
    plot(p1, p2; layout = (1, 2), size = (900, 350), margin = 5Plots.mm)
end
fe_fv_prony_uniaxial_strain()
```

## Multiple Prony Branches: Stress Relaxation
### Analytic solution
Ramp ``\ln\lambda = \dot{\varepsilon}t`` up to ``t_1`` and hold it afterwards. Each branch relaxes on its own time scale,

``q_b\left(t\right) = \frac{2}{3}\dot{\varepsilon}\tau_b\left(1 - e^{-t_1/\tau_b}\right)e^{-\left(t - t_1\right)/\tau_b}, \qquad t > t_1``

so during the hold the stress difference is a Prony series about the equilibrium value,

``\mathbf{\sigma}_{11} - \mathbf{\sigma}_{22} = \mu\left(\lambda_1^2 - 1\right)\lambda_1^{-5/3}
  + \frac{3}{\lambda_1}\sum_{b=1}^N G_bq_b\left(t\right), \qquad \lambda_1 = \lambda\left(t_1\right)``

Each branch relaxes over about a decade of time around its ``\tau_b``. With relaxation times a decade apart the decays
overlap into one smooth curve spanning several decades, which is the behavior a Prony series is used to fit.

### Verification
The left panel compares the stress difference with the analytic solution against the time since the hold began, on a
logarithmic axis. The right panel shows each branch's contribution ``3G_bq_b/\lambda``.
```@example
using ConstitutiveModels
using Plots

function fe_fv_prony_stress_relaxation()
    inputs = Dict(
        "density"           => 1.0,
        "bulk modulus"      => 100.0,
        "shear modulus"     => 1.0,
        "G neq 1"           => 3.0,
        "relaxation time 1" => 0.1,
        "G neq 2"           => 2.0,
        "relaxation time 2" => 1.0,
        "G neq 3"           => 1.0,
        "relaxation time 3" => 10.0
    )
    model = FeFv(3)
    props = initialize_props(model, inputs)
    μ, Gs, τs = props[3], props[4:2:end], props[5:2:end]

    ε̇, t_1, T = 1.0, 0.1, 100.0
    lnλ = t -> ε̇ * min(t, t_1)
    out = simulate_material_point(
        cauchy_stress, model, inputs, UniaxialStrain(t -> exp(lnλ(t))), T; num_steps = 20001
    )
    ts = map(x -> x.time, out)
    σs = map(x -> x.material_output, out)
    λs = exp.(lnλ.(ts))

    q(t, τ) = t ≤ t_1 ? (2 / 3) * ε̇ * τ * (1 - exp(-t / τ)) :
                        (2 / 3) * ε̇ * τ * (1 - exp(-t_1 / τ)) * exp(-(t - t_1) / τ)
    branches = [3 * G .* q.(ts, τ) ./ λs for (G, τ) in zip(Gs, τs)]
    s_eq = @. μ * (λs^2 - 1) * λs^(-5 / 3)
    s_an = s_eq .+ sum(branches)

    hold = findall(t -> t > t_1, ts)
    marks = hold[unique(round.(Int, exp10.(range(0, log10(length(hold)); length = 30))))]

    th = ts .- t_1
    p1 = plot(th[hold], s_an[hold]; xscale = :log10, label = "Analytic", xlabel = "t − t₁", ylabel = "σ₁₁ − σ₂₂")
    plot!(p1, th[hold], s_eq[hold]; label = "Equilibrium", linestyle = :dash)
    scatter!(p1, th[marks], map(σ -> σ[1, 1] - σ[2, 2], σs[marks]); label = "Model")
    p2 = plot(xscale = :log10, xlabel = "t − t₁", ylabel = "3 G_b q_b / λ")
    for b in 1:3
        plot!(p2, th[hold], branches[b][hold]; label = "τ = $(τs[b])")
    end
    plot(p1, p2; layout = (1, 2), size = (900, 350), margin = 5Plots.mm)
end
fe_fv_prony_stress_relaxation()
```
