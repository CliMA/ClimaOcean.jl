using ClimaOcean
using ClimaOcean: convert_to_teos10!, time_step
using Oceananigans
using Oceananigans.Units
using Oceananigans.Grids: φnode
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
end

@testset "Background diffusivity" begin
    grid = LatitudeLongitudeGrid(size = (4, 6, 3), longitude = (0, 40), latitude = (-60, 60), z = (-30, 0))

    @test ClimaOcean.background_diffusivity(1e-5, grid) == 1e-5

    κ = ClimaOcean.background_diffusivity(henyey_diffusivity, grid)
    @test κ isa Field{Center, Center, Nothing}

    for j in 1:6
        φ = φnode(1, j, 1, grid, Center(), Center(), Face())
        @test all(κ[i, j, 1] == henyey_diffusivity(0, φ, 0, 0) for i in 1:4)
    end

    # A column model diffuses a tracer identically with the function and with the field
    function diffused_tracer(κ)
        closure = VerticalScalarDiffusivity(κ = ClimaOcean.background_diffusivity(κ, grid))
        model = HydrostaticFreeSurfaceModel(grid; closure, tracers = :c, buoyancy = nothing)
        set!(model, c = (λ, φ, z) -> exp(z / 10))
        for _ in 1:5
            time_step!(model, 600)
        end
        return Array(interior(model.tracers.c))
    end

    @test diffused_tracer(henyey_diffusivity) ≈ diffused_tracer((λ, φ, z, t) -> henyey_diffusivity(λ, φ, z, t)) rtol = 1e-12
end
