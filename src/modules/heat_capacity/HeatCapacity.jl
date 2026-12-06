abstract type AbstractHeatCapacity <: AbstractConstitutiveModule end

# expected minimum interface
# function heat_capacity end
function helmholtz_free_energy end

"""
$(TYPEDEF)

Heat capacity linear in temperature about a reference temperature ``\\theta_0``,
with ``\\psi = -\\frac{c}{2\\theta_0}\\left(\\theta - \\theta_0\\right)^2``.

Properties: `["reference temperature", "specific heat capacity"]`.
"""
struct SimpleHeatCapacity <: AbstractHeatCapacity
end

num_properties(::SimpleHeatCapacity) = 2
num_state_variables(::SimpleHeatCapacity) = 0

function property_names(::SimpleHeatCapacity)
    return ["reference temperature", "specific heat capacity"]
end

"""
$(TYPEDSIGNATURES)

Zero: storing heat dissipates nothing.
"""
function dissipation(::SimpleHeatCapacity, props, ∇u, θ)
    return zero(typeof(θ))
end

"""
$(TYPEDSIGNATURES)

``\\eta = -\\partial\\psi/\\partial\\theta = \\frac{c}{\\theta_0}\\left(\\theta - \\theta_0\\right)``
"""
function entropy(::SimpleHeatCapacity, props, ∇u, θ)
    θ_0, c = props[1], props[2]
    η = (c / θ_0) * (θ - θ_0)
    return η
end

"""
$(TYPEDSIGNATURES)

``c_v = \\theta\\,\\partial\\eta/\\partial\\theta = c\\,\\theta/\\theta_0``
"""
function heat_capacity(::SimpleHeatCapacity, props, ∇u, θ)
    θ_0, c = props[1], props[2]
    return c * (θ / θ_0)
end

"""
$(TYPEDSIGNATURES)

``\\psi = -\\frac{c}{2\\theta_0}\\left(\\theta - \\theta_0\\right)^2``
"""
function helmholtz_free_energy(::SimpleHeatCapacity, props, ∇u, θ)
    θ_0, c = props[1], props[2]
    return -(c / (2. * θ_0)) * (θ - θ_0)^2
end
