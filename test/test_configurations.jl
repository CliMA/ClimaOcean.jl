using ClimaOcean
using ClimaOcean: convert_to_teos10!, time_step
using Oceananigans
using Oceananigans.Units
using Test

@testset "Absolute salinity reproduces the GSW check values" begin
    # The example of `gsw_SA_from_SP` in the GSW-Matlab documentation, at 188ᵒE, 4ᵒN and 10, 50, 125, 250, 600 and 1000 dbar
    Sᴾ = [34.5487, 34.7275, 34.8605, 34.6810, 34.5680, 34.5600]
    Sᴬ = [34.7118, 34.8915, 35.0256, 34.8472, 34.7366, 34.7324]

    grid = LatitudeLongitudeGrid(size = (1, 1, 6), longitude = (187.5, 188.5), latitude = (3.5, 4.5),
                                 z = [-1130, -870, -330, -170, -80, -20, 0])
    T = set!(CenterField(grid), 10)
    S = set!(CenterField(grid), reshape(reverse(Sᴾ), 1, 1, 6))
    convert_to_teos10!(T, S)

    @test reverse(vec(interior(S))) ≈ Sᴬ atol = 1e-4
end

@testset "Time-step schedules" begin
    schedule = TimeStepSchedule(4minutes, 60days => 30minutes, 365days => 45minutes)

    @test time_step(schedule, 0) == 4minutes
    @test time_step(schedule, 60days - 1) == 4minutes
    @test time_step(schedule, 60days) == 30minutes
    @test time_step(schedule, 400days) == 45minutes
    @test time_step(TimeStepSchedule(90minutes), 1000days) == 90minutes
end

@testset "OMIP configurations" begin
    for configuration in (OneDegree(), QuarterDegree(), TwelfthDegree())
        @test configuration isa OMIPConfiguration
    end

    @test isnothing(QuarterDegree().ocean.eddy_closure)
    @test OneDegree(biharmonic_timescale = 10days).ocean.biharmonic_timescale == 10days
    @test QuarterDegree(sea_ice_thickness_categories = 1).sea_ice.thickness_categories == 1
    @test TwelfthDegree().ocean.background_diffusivity === henyey_diffusivity
    @test henyey_diffusivity(0, 0, 0, 0) == 2e-6
    @test henyey_diffusivity(0, 90, 0, 0) ≈ 1e-5

    lateral_friction = OMp25Closure()
    @test isnothing(QuarterDegree().ocean.lateral_friction)
    @test QuarterDegree(; lateral_friction).ocean.lateral_friction === lateral_friction
end

@testset "OMp25Closure viscosities" begin
    grid = LatitudeLongitudeGrid(size = (8, 8, 4), longitude = (0, 8), latitude = (20, 28), z = (-400, 0), halo = (4, 4, 4))
    model = HydrostaticFreeSurfaceModel(grid; closure = OMp25Closure(), buoyancy = SeawaterBuoyancy(),
                                        tracers = (:T, :S), coriolis = HydrostaticSphericalCoriolis())
    set!(model, T = (λ, φ, z) -> 20 + z / 100, S = 35, u = (λ, φ, z) -> 0.1 * sind(45φ))

    ν₂, ν₄, Ld = model.closure_fields.ν₂, model.closure_fields.ν₄, model.closure_fields.Ld
    @test all(isfinite, interior(ν₂)) && all(isfinite, interior(ν₄))
    @test all(interior(Ld) .> 0)
    @test minimum(interior(ν₄)) > 0

    time_step!(model, 60)
    @test all(isfinite, interior(model.velocities.u))
end
