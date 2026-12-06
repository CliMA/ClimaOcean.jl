"""
ClimaOcean runs the Ocean Model Intercomparison Project (OMIP) simulations of NumericalEarth's ocean--sea ice model
at one, one quarter and one twelfth of a degree, and evaluates them against observations.
"""
module ClimaOcean

export OneDegree, QuarterDegree, TwelfthDegree, OMIPConfiguration, OMp25Closure,
       omip_simulation, add_omip_diagnostics!,
       TimeStepSchedule, TotalWaterNormalization, henyey_diffusivity,
       OMIPOutput, omip_figures,
       BoyerMontegutMonthly, HadISSTMonthly, NCEPMonthly

# Figures, implemented in the Makie extension
export sea_surface_temperature_bias, sea_surface_salinity_bias, sea_surface_height, mixed_layer_depth,
       sea_ice_concentration, sea_ice_concentration_bias, surface_fluxes, wind_stress,
       sea_surface_height_variability, sea_ice_extent, sea_ice_area, arctic_sea_ice_volume,
       sea_ice_area_time_series, arctic_sea_ice_volume_time_series, kinetic_energy, global_drift,
       mean_profiles, zonal_mean_sections, zonal_mean_drift, zonal_mean_mixed_layer_depth, drift_profiles,
       strait_transports, atlantic_overturning, near_surface_currents, equatorial_undercurrent,
       atlantic_overturning_at_rapid, sea_level_drift, content_conservation, barotropic_streamfunction,
       arctic_freshwater_transports, zonal_rms_bias, rms_bias_profiles

using Oceananigans
using Oceananigans.Units
using Oceananigans: fields
using Oceananigans.Architectures: architecture, cpu_architecture, on_architecture
using Oceananigans.BuoyancyFormulations: ∂z_b
using Oceananigans.Coriolis: fᶠᶠᵃ
using Oceananigans.Grids: λnode, φnode, znode, peripheral_node, surface_kernel_parameters
using Oceananigans.ImmersedBoundaries: inactive_node
using Oceananigans.Models: buoyancy_operation
using Oceananigans.Operators: Az, Axᶠᶜᶜ, Ayᶜᶠᶜ, Δzᶜᶜᶜ, Δz⁻¹ᶜᶠᶜ, δzᵃᵃᶜ, ℑxᶜᵃᵃ, ℑxᶠᵃᵃ, ℑyᵃᶜᵃ, ℑyᵃᶠᵃ,
                             Δxᶜᶜᶜ, Δyᶜᶜᶜ, Δzᶜᶜᶠ, ℑxyᶜᶜᵃ, ℑxyᶠᶠᵃ, ∂xᶜᶜᶜ, ∂yᶜᶜᶜ, ∂xᶠᶠᶜ, ∂yᶠᶠᶜ, div_xyᶜᶜᶜ, ζ₃ᶠᶠᶜ
using Oceananigans.TurbulenceClosures: IsopycnalSkewSymmetricDiffusivity, κ_ϵSyᶜᶠᶠ, AbstractScalarDiffusivity,
                                       ExplicitTimeDiscretization, HorizontalFormulation, buoyancy_force,
                                       buoyancy_tracers, δ★ᶜᶜᶜ, ζ★ᶠᶠᶜ
using Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities: CATKEMixingLength
using Oceananigans.Utils: launch!, prettysummary

using NumericalEarth
using NumericalEarth.DataWrangling: SurfaceFluxRestoring, ConservativeSurfaceFluxRestoring,
                                    ConservativeSurfaceFluxRestoringCallback
using NumericalEarth.DataWrangling.SeaWiFS: SeaWiFSMonthly
using NumericalEarth.Diagnostics: MixedLayerDepthField
using NumericalEarth.EarthSystemModels: AtmosphericThermodynamics
using NumericalEarth.EarthSystemModels.InterfaceComputations: LargeYeagerTransferCoefficients,
                                                              COARELogarithmicSimilarityProfile,
                                                              ConvectiveGustiness,
                                                              ImpureSaturationSpecificHumidity,
                                                              GillSaturationEnhancement,
                                                              ThreeEquationHeatFlux,
                                                              MomentumBasedFrictionVelocity,
                                                              atmosphere_sea_ice_stability_functions
using NumericalEarth.Lands: global_grid_size
using NumericalEarth.SeaIces: sea_ice_dynamics, default_snow_thermodynamics

using ClimaSeaIce: ConductiveFlux, IncrementalRemapping, UniformThicknessDistribution
using GibbsSeaWater: gsw_ct_from_t, gsw_sa_from_sp
using WorldOceanAtlasTools: WorldOceanAtlasTools

using Dates: DateTime
using JLD2: ZstdFilter
using KernelAbstractions: @index, @kernel
using Printf: @sprintf

include("Observations/Observations.jl")
using .Observations: BoyerMontegutMonthly, HadISSTMonthly, NCEPMonthly

include("initial_conditions.jl")
include("time_step_schedule.jl")
include("omp25_lateral_friction.jl")
include("configurations.jl")
include("omip_simulation.jl")
include("diagnostics.jl")
include("omip_output.jl")
include("figures.jl")

end # module
