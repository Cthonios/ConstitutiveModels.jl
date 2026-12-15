# Phase Field Fracture

```@meta
CurrentModule = ConstitutiveModels
```

Phase field models regularize a crack with a scalar phase ``d``, which is
``0`` in intact material and ``1`` in fully broken material, spread over a
band of width ``\sim\ell``. Displacement and phase are both unknowns, and a
quasi-static step minimizes

``\Pi(\mathbf{u}, d) = \int_\Omega \psi\left(\nabla\mathbf{u}, d, \nabla d\right)\,dV - \Pi_{ext}(\mathbf{u})``

subject to ``0 \le d \le 1`` and, for irreversible damage,
``d \ge d_n``. The bounds belong to the solver and not to the material: the
models here only provide ``\psi`` and its derivatives, so they stay
independent of the discretization and of how the bounds are enforced. In
Cthonios.jl the bounds are imposed by `BoundConstrainedObjective` and
`BoundConstrainedSolver`, with the coupled kernels in `PhaseFieldSolidMechanics`.

## Interface

A phase field model subtypes [`AbstractPhaseFieldModel`](@ref), which is an
`AbstractHyperelasticModel` whose methods take the phase and its gradient
after the temperature,

```julia
helmholtz_free_energy(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
pk1_stress(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
material_tangent(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)
phase_field_gradients(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)  # (P, f, q)
phase_field_hessians(model, props, Z_old, Z_new, Δt, ∇u, θ, d, ∇d)   # (𝔸, B, c, h, G)
```

with ``\nabla\mathbf{u}`` a `Tensor{2, 3}`, ``d`` a scalar and ``\nabla d``
a `Vec{3}`. The first derivatives are

``\mathbf{P} = \frac{\partial\psi}{\partial\nabla\mathbf{u}}, \qquad
  f = \frac{\partial\psi}{\partial d}, \qquad
  \mathbf{q} = \frac{\partial\psi}{\partial\nabla d}``

and the second derivatives

``\mathbb{A} = \frac{\partial^2\psi}{\partial\nabla\mathbf{u}\,\partial\nabla\mathbf{u}}, \quad
  \mathbf{B} = \frac{\partial^2\psi}{\partial\nabla\mathbf{u}\,\partial d}, \quad
  c = \frac{\partial^2\psi}{\partial d^2}, \quad
  \mathbf{h} = \frac{\partial^2\psi}{\partial d\,\partial\nabla d}, \quad
  \mathbf{G} = \frac{\partial^2\psi}{\partial\nabla d\,\partial\nabla d}``

With shape functions ``N_a``, the element residual of node ``a`` is
``r^u_{ai} = P_{iJ}\,\partial N_a/\partial X_J`` and
``r^d_a = f N_a + q_J\,\partial N_a/\partial X_J``, and the blocks above
assemble the element stiffness. The coupling
``\partial^2\psi/\partial\nabla\mathbf{u}\,\partial\nabla d`` is assumed to
vanish, as it does whenever the gradient term only regularizes the crack
surface.

Only `helmholtz_free_energy` is required. `pk1_stress`, `material_tangent`,
`phase_field_gradients` and `phase_field_hessians` default to automatic
differentiation of it, which is convenient for prototyping a new model. The
models below override all of them with analytic expressions, and their tests
check those against the AD defaults.

## Threshold models

Both models use the crack surface density of OptimiSM's threshold models,
an AT1 type regularization linear in ``d``,

``\psi_c = \frac{3 G_c}{8}\left(\frac{d}{\ell} + \ell\,\nabla d\cdot\nabla d\right)``

whose integral over a fully developed crack is ``G_c`` per unit crack
area. The degradation function is

``g(d) = (1 - k)(1 - d)^2 + k``

with an optional residual stiffness ``k`` (zero by default), which keeps a
fraction ``k`` of the stiffness of fully broken material so that elements
inside a crack cannot collapse. Volumetric energy is only degraded in
expansion, so the elastic energy splits as

``\psi_e = g(d)\,\psi^+ + \psi^-, \qquad
  \psi^+ = \mu\,\mathrm{dev}\,\boldsymbol{\epsilon}:\mathrm{dev}\,\boldsymbol{\epsilon}
         + \chi\,\frac{\kappa}{2}\left(\mathrm{tr}\,\boldsymbol{\epsilon}\right)^2, \qquad
  \psi^- = (1 - \chi)\,\frac{\kappa}{2}\left(\mathrm{tr}\,\boldsymbol{\epsilon}\right)^2``

with ``\chi = 1`` for ``\mathrm{tr}\,\boldsymbol{\epsilon} > 0`` and
``\chi = 0`` otherwise. As ``\partial\psi_c/\partial d`` is nonzero at
``d = 0``, the material is linear elastic until the driving energy reaches
the threshold

``\psi^+ = \frac{3 G_c}{16\,\ell\,(1 - k)}``

at which the phase starts to grow. Below it the phase sits on its lower
bound, so these models must be solved with ``d \ge 0`` enforced.

All derivatives in ``d`` act on ``g`` alone,

``f = g'(d)\,\psi^+ + \frac{3 G_c}{8\ell}, \qquad
  c = g''(d)\,\psi^+, \qquad
  \mathbf{q} = \frac{3 G_c \ell}{4}\nabla d, \qquad
  \mathbf{h} = \mathbf{0}, \qquad
  \mathbf{G} = \frac{3 G_c \ell}{4}\mathbf{I}``

with additional terms for plasticity below.

### Properties

| Input | Symbol | Required |
| ----- | ------ | -------- |
| `"density"` | ``\rho`` | yes |
| two elastic constants, see [`ElasticConstants`](@ref) | ``\kappa``, ``\mu`` | yes |
| `"critical energy release rate"` | ``G_c`` | yes |
| `"regularization length"` | ``\ell`` | yes |
| `"residual stiffness"` | ``k`` | no, default ``0`` |
| `"yield stress"` | ``Y_0`` | `PhaseFieldThresholdPlastic` only |
| `"hardening modulus"` | ``H`` | `PhaseFieldThresholdPlastic` only |

For a mesh to resolve the crack band, the element size along the crack
path should be a fraction of ``\ell``. Under-resolved regions, and cracks
along boundaries where the displacement is prescribed, can be cheaper than
the physical crack: fixing ``d = 0`` on loaded boundaries avoids the
latter.

## PhaseFieldThreshold

The elastic model of OptimiSM's `PhaseFieldThreshold`. The strain is the
logarithmic strain ``\mathbf{E} = \frac{1}{2}\ln\mathbf{C}`` by default, or
the linear strain ``\boldsymbol{\epsilon} = \mathrm{sym}\,\nabla\mathbf{u}``
with `PhaseFieldThreshold(; finite_deformations = false)`. There are no
state variables.

The stress conjugate to the strain is
``\mathbf{T} = g\,\mathbf{T}^+ + \mathbf{T}^-`` with
``\mathbf{T}^+ = 2\mu\,\mathrm{dev}\,\mathbf{E} + \chi\kappa\,\mathrm{tr}\,\mathbf{E}\,\mathbf{I}``.
For the logarithmic strain it is coaxial with ``\mathbf{C}``, so as for
[`Hencky`](@ref) the stresses are

``\mathbf{S} = \mathbf{C}^{-1}\mathbf{T}, \qquad \mathbf{P} = \mathbf{F}\mathbf{S}``

and the material tangent follows from the moduli

``\mathbb{H} = \frac{\partial\mathbf{T}}{\partial\mathbf{E}}
  = 2 g\mu\,\mathbb{I}^{dev} + (g\chi + 1 - \chi)\,\kappa\,\mathbf{I}\otimes\mathbf{I}``

through the derivative of ``\ln\mathbf{C}``. With the linear strain,
``\mathbf{P} = \mathbf{T}`` and ``\mathbb{A} = \mathbb{H}``. The coupling
block is ``\mathbf{B}``, the same map applied to ``g'(d)\,\mathbf{T}^+``.

```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["models/PhaseFieldThreshold.jl"]
```

## PhaseFieldThresholdPlastic

The small strain elastoplastic model of OptimiSM's
`PhaseFieldThresholdPlastic`, ``J_2`` plasticity with linear isotropic
hardening coupled to the threshold phase field. The strain splits additively,
``\boldsymbol{\epsilon} = \boldsymbol{\epsilon}^e + \boldsymbol{\epsilon}^p``,
and `helmholtz_free_energy` returns the incremental potential

``W = g(d)\,\mu\,\mathrm{dev}\,\boldsymbol{\epsilon}^e:\mathrm{dev}\,\boldsymbol{\epsilon}^e
    + g_v\,\frac{\kappa}{2}\left(\mathrm{tr}\,\boldsymbol{\epsilon}\right)^2
    + Y_0\,\bar{\epsilon}^p + \frac{H}{2}\left(\bar{\epsilon}^p\right)^2 + \psi_c``

minimized over the plastic increment, with ``g_v = g`` in expansion and
``1`` otherwise. The state is
``\mathcal{Z} = (\boldsymbol{\epsilon}^p, \bar{\epsilon}^p)``, the six
components of the plastic strain followed by the equivalent plastic strain.
Every method computes the update from `Z_old` and writes it to `Z_new`.

**Return map.** With the trial deviatoric strain
``\mathbf{e} = \mathrm{dev}\left(\boldsymbol{\epsilon} - \boldsymbol{\epsilon}^p_n\right)``,
``\hat{\mathbf{n}} = \mathbf{e}/\|\mathbf{e}\|`` and the flow direction
``\mathbf{N} = \sqrt{3/2}\,\hat{\mathbf{n}}``, the trial Mises stress is
degraded, so damage also softens the yield response,

``q^{tr} = \sqrt{6}\,g\mu\,\|\mathbf{e}\|``

For linear hardening the update has a closed form,

``\Delta\bar{\epsilon}^p = \frac{\langle q^{tr} - Y_0 - H\bar{\epsilon}^p_n\rangle}{3 g\mu + H}, \qquad
  \boldsymbol{\epsilon}^p = \boldsymbol{\epsilon}^p_n + \Delta\bar{\epsilon}^p\,\mathbf{N}``

**Stress.** The Cauchy stress, equal to ``\mathbf{P}`` at small strain, is

``\boldsymbol{\sigma} = S\,\hat{\mathbf{n}} + (g\chi + 1 - \chi)\,\kappa\,\mathrm{tr}\,\boldsymbol{\epsilon}\,\mathbf{I}, \qquad
  S = 2 g\mu\left(\|\mathbf{e}\| - \sqrt{3/2}\,\Delta\bar{\epsilon}^p\right)``

**Consistent tangent.** On the plastic branch

``\mathbb{A} = \frac{S}{\|\mathbf{e}\|}\left(\mathbb{I}^{dev} - \hat{\mathbf{n}}\otimes\hat{\mathbf{n}}\right)
  + \frac{2 g\mu H}{3 g\mu + H}\,\hat{\mathbf{n}}\otimes\hat{\mathbf{n}}
  + (g\chi + 1 - \chi)\,\kappa\,\mathbf{I}\otimes\mathbf{I}``

which reduces to the elastic moduli when ``\Delta\bar{\epsilon}^p = 0``.

**Phase derivatives.** Since the return map makes ``W`` stationary in the
plastic increment, ``f`` is the threshold expression with
``\psi^+ = \mu\left(\|\mathbf{e}\| - \sqrt{3/2}\,\Delta\bar{\epsilon}^p\right)^2 + \chi\frac{\kappa}{2}\left(\mathrm{tr}\,\boldsymbol{\epsilon}\right)^2``.
The increment depends on ``g`` through the degraded trial stress,

``\frac{\partial\Delta\bar{\epsilon}^p}{\partial g} = \frac{\mu\left(\sqrt{6}\,\|\mathbf{e}\|\,H + 3\left(Y_0 + H\bar{\epsilon}^p_n\right)\right)}{\left(3 g\mu + H\right)^2}``

which adds to the second derivatives

``\mathbf{B} = g'\left(\frac{\partial S}{\partial g}\,\hat{\mathbf{n}} + \chi\kappa\,\mathrm{tr}\,\boldsymbol{\epsilon}\,\mathbf{I}\right), \qquad
  c = g''\,\psi^+ - 2\sqrt{3/2}\,\mu\,g'^2\left(\|\mathbf{e}\| - \sqrt{3/2}\,\Delta\bar{\epsilon}^p\right)\frac{\partial\Delta\bar{\epsilon}^p}{\partial g}``

with ``\partial S/\partial g = 2\mu\left(\|\mathbf{e}\| - \sqrt{3/2}\,\Delta\bar{\epsilon}^p\right) - 2\sqrt{3/2}\,g\mu\,\partial\Delta\bar{\epsilon}^p/\partial g``.

Plastic flow caps the deviatoric energy at ``Y^2/(6\mu)`` for the current
flow stress ``Y``. When the yield stress is low, the damage threshold is
reached through the volumetric energy, so cracks nucleate where the
hydrostatic tension is high, ahead of the plastic zone of a notch.

```@autodocs
Modules = [ConstitutiveModels]
Order   = [:type, :function]
Pages   = ["models/PhaseFieldThresholdPlastic.jl"]
```

## Example

```julia
using ConstitutiveModels
using Tensors

model = PhaseFieldThresholdPlastic()
props = initialize_props(model, Dict{String, Any}(
    "density"                      => 1.,
    "Young's modulus"              => 100.,
    "Poisson's ratio"              => 0.3,
    "critical energy release rate" => 1.,
    "regularization length"        => 0.1,
    "yield stress"                 => 1.,
    "hardening modulus"            => 1.
))
Z_old = initialize_state(model)
Z_new = copy(Z_old)

∇u = Tensor{2, 3, Float64, 9}((0.02, 0., 0., 0., 0., 0., 0., 0., 0.))
d, ∇d = 0.1, zero(Vec{3, Float64})

P, f, q = phase_field_gradients(model, props, Z_old, Z_new, 0., ∇u, 0., d, ∇d)
𝔸, B, c, h, G = phase_field_hessians(model, props, Z_old, Z_new, 0., ∇u, 0., d, ∇d)
Z_new[7]  # equivalent plastic strain after the step
```
