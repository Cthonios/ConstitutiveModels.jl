module ConstitutiveModels

# input helpers
export ElasticConstants
export get_complex_property,
       get_real_property,
       get_string_property

# methods
export as_tensor,
       bulk_modulus,
       cauchy_stress,
       cauchy_stress_temperature_modulus,
       deformation_gradient,
       density,
       displacement_gradient,
       dissipation,
       entropy,
       heat_capacity,
       heat_flux,
       has_volumetric_isochoric_split,
       helmholtz_free_energy,
       initialize_props,
       initialize_state,
       isochoric_helmholtz_free_energy,
       isochoric_material_tangent,
       isochoric_pk1_stress,
       linear_strain,
       material_tangent,
       num_properties,
       num_state_variables,
       pk1_stress,
       pk1_stress_and_material_tangent,
       pk2_stress,
       pow,
       property_names,
       p_wave_modulus,
       phase_field_gradients,
       phase_field_hessians,
       phase_potential_density,
       simulate_material_point,
       spatial_tangent,
       state_variable_names,
       strain_energy_density,
       velocity_gradient,
       volumetric_strain,
       volumetric_strain_derivative,
       volumetric_strain_second_derivative
# heat conduction models
export FouriersLaw
# hyperelasticity models
export ArrudaBoyce,
       Gent,
       Hencky,
       LinearElasticity,
       MooneyRivlin,
       NeoHookean,
       SaintVenantKirchhoff,
       SethHill
# isotropic hardening models
export LinearIsotropicHardening,
       NoIsotropicHardening,
       Voce
# material symmetry types
export Isotropy
# objective stress rates
export TruesdellCauchyStressRate
# simple motions for testing
export BiaxialStrain,
       IsochoricUniaxialStress,
       PureShearStrain,
       SimpleShear,
       UniaxialStrain,
       UniaxialStressDisplacementControl
# thermal expansion
export LinearThermalExpansion
# yield surfaces
export VonMises

# actual models
export FeFv
export FiniteDefJ2Plasticity
export Hyperelastic
export Hypoelastic
export LinearElastic
export LinearElastoplastic
export LinearThermoelastic
export LinearViscoelastic
export PhaseFieldThreshold
export PhaseFieldThresholdPlastic
export Thermal

# dependencies
using Distributions
using DocStringExtensions
using ForwardDiff
using InverseLangevinApproximations
using Roots
using StaticArrays
using Tensors

include("utils/Eigen.jl")
include("utils/ElasticConstants.jl")
include("utils/Kinematics.jl")
include("utils/MaterialSymmetry.jl")
include("utils/Properties.jl")
include("utils/SafeLog.jl")
include("utils/StateVariables.jl")
include("utils/TensorUtils.jl")

include("Interface.jl")

# modules
include("modules/heat_capacity/HeatCapacity.jl")
include("modules/heat_conduction/HeatConduction.jl")
include("modules/hyperelasticity/Hyperelasticity.jl")
include("modules/objective_stress_rates/ObjectiveStressRates.jl")
include("modules/plasticity/Plasticity.jl")
include("modules/thermal_expansion/ThermalExpansion.jl")

# models
include("models/FeFv.jl")
include("models/FiniteDefJ2Plasticity.jl")
include("models/Hyperelastic.jl")
include("models/Hypoelastic.jl")
include("models/LinearElastic.jl")
include("models/LinearElastoplastic.jl")
include("models/LinearThermoelastic.jl")
include("models/LinearViscoelastic.jl")
include("models/PhaseFieldThreshold.jl")
include("models/PhaseFieldThresholdPlastic.jl")
include("models/Thermal.jl")

# some testing utils
# TODO should we move this elsewhere?
include("utils/SimpleMotions.jl")

end