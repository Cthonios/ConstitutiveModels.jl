# Finite-deformation viscoelasticity with N Maxwell (Prony) branches in
# parallel with an equilibrium branch (OptiMiSM's HyperViscoelastic and
# MultiBranchHyperViscoelastic models).
#
# Each branch b has its own split and flow rule,
#
#   F = Fᵉ_b Fᵛ_b,  Eᵉ_b = ½ ln(Fᵉ_bᵀ Fᵉ_b),  Dᵛ_b = dev Eᵉ_b / τ_b,  η_b = G_b τ_b
#
# Algorithm for branch b, from Fᵛ_{b,n} and F_{n+1}:
#   1. trial:      Fᵉ_tr = F Fᵛ_n⁻¹,  Eᵉ_tr = ½ ln(Fᵉ_trᵀ Fᵉ_tr)
#   2. return map: backward Euler on the log strain,
#                  Dᵛ = dev Eᵉ_tr / (τ + Δt),  ΔEᵛ = Δt Dᵛ,  Eᵉ = Eᵉ_tr − ΔEᵛ
#   3. update:     Fᵛ_{n+1} = exp(ΔEᵛ) Fᵛ_n
#   4. potential:  W_b = G ‖dev Eᵉ‖² + Δt η ‖Dᵛ‖²
#   5. stress:     ΔEᵛ makes W_b stationary, so T = ∂W_b/∂Eᵉ_tr = 2 G dev Eᵉ
#   6. tangent:    𝔻 = dT/dEᵉ_tr = 2 G 𝕀_dev : (𝕀 − β 𝕀_dev)
#                    = 2 G (1 − β) 𝕀_dev,  β = Δt / (τ + Δt)
# T and 𝔻 are pushed to Fᵉ_tr through ½ ln C and pulled back through Fᵛ_n⁻¹.
# The branches are uncoupled, so W, P and 𝔸 are W_eq, P_eq and 𝔸_eq plus the
# sum over branches.

"""
$(TYPEDEF)
Finite-deformation viscoelastic model with an equilibrium hyperelastic branch
`model_eq` in parallel with `N` Maxwell (Prony) branches, each on its own
multiplicative split ``\\mathbf{F} = \\mathbf{F}^e_b\\mathbf{F}^v_b``.

Constructors: `FeFv()` and `FeFv(model_eq)` give one branch, and
`FeFv(N)` and `FeFv(model_eq, N)` give `N` branches. The equilibrium branch
defaults to `NeoHookean()`, as in OptiMiSM.

Properties are `[ρ, eq props..., G_1, τ_1, ..., G_N, τ_N]`. The inputs are
`"density"`, the equilibrium module's inputs and, for each branch,
`"G neq b"` and `"relaxation time b"`. With one branch they are `"G neq"`
and `"relaxation time"`. The state is ``\\mathbf{F}^v_1, ..., \\mathbf{F}^v_N``,
each stored column-major.
$(TYPEDFIELDS)
"""
struct FeFv{N, M <: AbstractHyperelasticity} <: AbstractHyperelasticModel
    model_eq::M

    function FeFv{N}(model_eq::M) where {N, M <: AbstractHyperelasticity}
        N isa Int && N ≥ 1 || throw(ArgumentError("FeFv needs at least one Prony branch, got $N"))
        return new{N, M}(model_eq)
    end
end

FeFv(model_eq::AbstractHyperelasticity, num_prony_terms::Int) = FeFv{num_prony_terms}(model_eq)
FeFv(model_eq::AbstractHyperelasticity) = FeFv(model_eq, 1)
FeFv(num_prony_terms::Int) = FeFv(NeoHookean(), num_prony_terms)
FeFv() = FeFv(NeoHookean(), 1)

num_prony_terms(::FeFv{N}) where N = N

function _fefv_branch_property_names(model::FeFv, b)
    num_prony_terms(model) == 1 && return ["G neq", "relaxation time"]
    return ["G neq $b", "relaxation time $b"]
end

"""
$(TYPEDSIGNATURES)
"""
function initialize_props(model::FeFv, inputs::Dict{String})
    branch_names = mapreduce(b -> _fefv_branch_property_names(model, b), vcat, 1:num_prony_terms(model))
    return [
        get_real_property(inputs, "density"),
        initialize_props(model.model_eq, inputs)...,
        map(x -> get_real_property(inputs, x), branch_names)...
    ]
end

"""
Initial state: ``\\mathbf{F}^v_b = \\mathbf{I}`` for every branch.
$(TYPEDSIGNATURES)
"""
function initialize_state(model::FeFv, float_type = Float64)
    return repeat(float_type[1, 0, 0, 0, 1, 0, 0, 0, 1], num_prony_terms(model))
end

num_properties(model::FeFv) = 1 + num_properties(model.model_eq) + 2 * num_prony_terms(model)
num_state_variables(model::FeFv) = 9 * num_prony_terms(model)

function property_names(model::FeFv)
    branch_names = mapreduce(b -> _fefv_branch_property_names(model, b), vcat, 1:num_prony_terms(model))
    return ["density", property_names(model.model_eq)..., branch_names...]
end

function state_variable_names(model::FeFv)
    num_prony_terms(model) == 1 && return state_variable_names(Tensor{2, 3, Float64, 9}, "Fv")
    return mapreduce(
        b -> state_variable_names(Tensor{2, 3, Float64, 9}, "Fv_$b"), vcat, 1:num_prony_terms(model)
    )
end

function unpack_state(::FeFv, Z, b::Int = 1)
    offset = 9 * (b - 1)
    return Tensor{2, 3, eltype(Z), 9}(ntuple(i -> Z[offset + i], Val(9)))
end

@inline _fefv_value(x::ForwardDiff.Dual) = _fefv_value(ForwardDiff.value(x))
@inline _fefv_value(x::Number) = x

@inline function _fefv_branch_props(model::FeFv, props, b)
    offset = 1 + num_properties(model.model_eq) + 2 * (b - 1)
    return props[offset + 1], props[offset + 2]
end

@inline function _fefv_sum_branches(f, ::FeFv{N}) where N
    return mapreduce(f, +, ntuple(identity, Val(N)))
end

# Steps 1 and 2 of the algorithm for branch b.
@inline function _fefv_return_map(model::FeFv, props, Fv_old, Δt, ∇u, b)
    G_neq, τ = _fefv_branch_props(model, props, b)
    Fv_inv   = inv(Fv_old)
    Fe_tr    = (one(∇u) + ∇u) ⋅ Fv_inv
    Ee_tr    = _hencky_strain(Fe_tr - one(Fe_tr))
    Dv       = dev(Ee_tr) / (τ + Δt)
    ΔEv      = Δt * Dv
    Ee       = Ee_tr - ΔEv
    β        = Δt / (τ + Δt)
    return (; G_neq, τ, β, Fv_old, Fv_inv, Fe_tr, Dv, ΔEv, Ee)
end

# Step 3, on the primal values.
function _fefv_update_state!(model::FeFv, props, Z_old, Z_new, Δt, ∇u)
    ∇u_v = Tensor{2, 3}(map(_fefv_value, ∇u.data))
    Δt_v = _fefv_value(Δt)
    for b in 1:num_prony_terms(model)
        Fv_old = Tensor{2, 3}(map(_fefv_value, unpack_state(model, Z_old, b).data))
        rm = _fefv_return_map(model, props, Fv_old, Δt_v, ∇u_v, b)
        Z_new[9 * (b - 1) + 1:9 * b] .= (_matrix_function(exp, rm.ΔEv) ⋅ rm.Fv_old).data
    end
    return nothing
end

# Step 4 for one branch.
@inline function _fefv_branch_energy(rm, Δt)
    devEe = dev(rm.Ee)
    return rm.G_neq * dcontract(devEe, devEe) + Δt * rm.G_neq * rm.τ * dcontract(rm.Dv, rm.Dv)
end

# Step 5: stress conjugate to Eᵉ_tr.
@inline _fefv_log_stress(rm) = 2 * rm.G_neq * dev(rm.Ee)

@inline function _fefv_branch_pk1_stress(rm)
    S_e = inv(tdot(rm.Fe_tr)) ⋅ _fefv_log_stress(rm)
    return rm.Fe_tr ⋅ S_e ⋅ rm.Fv_inv'
end

# Step 6: 𝔻 = 2 G 𝕀_dev : (𝕀 − β 𝕀_dev), then the pull-back through Fᵛ_n.
@inline function _fefv_branch_material_tangent(rm)
    I     = one(rm.Ee)
    IxI   = I ⊗ I
    Isym  = 0.5 * (otimesu(I, I) + otimesl(I, I))
    I_dev = Isym - IxI / 3
    𝔻     = 2 * rm.G_neq * (I_dev ⊡ (Isym - rm.β * I_dev))
    A_e   = _log_strain_material_tangent(rm.Fe_tr, _fefv_log_stress(rm), 𝔻)
    return Tensor{4, 3}((i, L, j, M) -> sum(
        A_e[i, N, j, Q] * rm.Fv_inv[L, N] * rm.Fv_inv[M, Q]
        for N in 1:3, Q in 1:3
    ))
end

"""
Incremental potential
``W_{eq} + \\sum_b G_b\\|dev\\,\\mathbf{E}^e_b\\|^2 + \\Delta t\\,\\eta_b\\|\\mathbf{D}^v_b\\|^2``
after the return map, with the viscous state written to `Z_new`.
$(TYPEDSIGNATURES)
"""
function helmholtz_free_energy(
    model::FeFv,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    _fefv_update_state!(model, props, Z_old, Z_new, Δt, ∇u)
    props_eq = module_props(model.model_eq, props, 2)
    W_neq = _fefv_sum_branches(model) do b
        _fefv_branch_energy(_fefv_return_map(model, props, unpack_state(model, Z_old, b), Δt, ∇u, b), Δt)
    end
    return helmholtz_free_energy(model.model_eq, props_eq, ∇u, θ) + W_neq
end

"""
``\\mathbf{P} = \\mathbf{P}_{eq} + \\sum_b\\mathbf{F}^e_{b,tr}\\mathbf{C}^{e,-1}_{b,tr}\\mathbf{T}_b\\mathbf{F}^{v,-T}_{b,n}``
with ``\\mathbf{T}_b = 2G_b\\,dev\\,\\mathbf{E}^e_b``, the stress conjugate to the trial log strain, and the
viscous state written to `Z_new`.
$(TYPEDSIGNATURES)
"""
function pk1_stress(
    model::FeFv,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    _fefv_update_state!(model, props, Z_old, Z_new, Δt, ∇u)
    props_eq = module_props(model.model_eq, props, 2)
    P_neq = _fefv_sum_branches(model) do b
        _fefv_branch_pk1_stress(_fefv_return_map(model, props, unpack_state(model, Z_old, b), Δt, ∇u, b))
    end
    return pk1_stress(model.model_eq, props_eq, ∇u, θ) + P_neq
end

"""
Consistent algorithmic tangent
``\\mathbb{A}_{iLjM} = \\mathbb{A}^{eq}_{iLjM} + \\sum_b\\mathbb{A}^e_{b,iNjQ}F^{v,-1}_{b,LN}F^{v,-1}_{b,MQ}``,
where ``\\mathbb{A}^e_b`` is the tangent at ``\\mathbf{F}^e_{b,tr}`` built from the algorithmic modulus
``\\mathbb{D}_b = 2G_b\\left(1 - \\beta_b\\right)\\mathbb{I}_{dev}``. The viscous state is written to `Z_new`.
$(TYPEDSIGNATURES)
"""
function material_tangent(
    model::FeFv,
    props, Z_old, Z_new, Δt, ∇u, θ
)
    _fefv_update_state!(model, props, Z_old, Z_new, Δt, ∇u)
    props_eq = module_props(model.model_eq, props, 2)
    A_neq = _fefv_sum_branches(model) do b
        _fefv_branch_material_tangent(_fefv_return_map(model, props, unpack_state(model, Z_old, b), Δt, ∇u, b))
    end
    return material_tangent(model.model_eq, props_eq, ∇u, θ) + A_neq
end

# The instantaneous (glassy) modulus, Δt → 0, bounds the wave speed.
function p_wave_modulus(model::FeFv, props)
    props_eq = module_props(model.model_eq, props, 2)
    G_neq = _fefv_sum_branches(b -> first(_fefv_branch_props(model, props, b)), model)
    return p_wave_modulus(model.model_eq, props_eq) + 4 * G_neq / 3
end
