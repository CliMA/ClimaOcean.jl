using ClimaOcean
using ClimaOcean: convert_to_teos10!, sea_ice_grid, time_step
using Oceananigans
using Oceananigans.Grids: φnode, inactive_node
using Oceananigans.Units
using Oceananigans.Utils: get_active_cells_map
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
    @test isnothing(OneDegree().sea_ice.immersed_latitudes)
    @test OneDegree(sea_ice_immersed_latitudes = (-50, 35)).sea_ice.immersed_latitudes == (-50, 35)
    @test TwelfthDegree().ocean.background_diffusivity === henyey_diffusivity
    @test henyey_diffusivity(0, 0, 0, 0) == 2e-6
    @test henyey_diffusivity(0, 90, 0, 0) ≈ 1e-5
end

@testset "Sea ice grid with immersed latitudes" begin
    south, north = -50, 35
    land(λ, φ) = (cosd(λ - 40) > 0.9) & (abs(φ) < 70)
    bottom_height(λ, φ) = land(λ, φ) ? 100 : -300

    underlying_grids = (LatitudeLongitudeGrid(size = (24, 16, 4), halo = (4, 4, 4), longitude = (0, 360),
                                              latitude = (-80, 80), z = (-400, 0)),
                        TripolarGrid(size = (40, 30, 4), halo = (4, 4, 4), z = (-400, 0)))

    for underlying_grid in underlying_grids
        grid = ImmersedBoundaryGrid(underlying_grid, GridFittedBottom(bottom_height); active_cells_map = true)
        Nx, Ny, Nz = size(grid)

        @test sea_ice_grid(grid, nothing) === grid

        banded_grid = sea_ice_grid(grid, (south, north))
        @test banded_grid.underlying_grid === underlying_grid

        centers = (Center(), Center(), Center())
        latitude = [φnode(i, j, Nz, grid, centers...) for i in 1:Nx, j in 1:Ny]
        ocean_land = [inactive_node(i, j, Nz, grid, centers...) for i in 1:Nx, j in 1:Ny]
        sea_ice_land = [inactive_node(i, j, Nz, banded_grid, centers...) for i in 1:Nx, j in 1:Ny]
        band = @. (south < latitude) & (latitude < north)

        @test any(band) && !all(band)
        @test any(ocean_land .& .!band)
        @test sea_ice_land == ocean_land .| band
        @test length(get_active_cells_map(banded_grid, Val(:xy))) == count(!, sea_ice_land)
    end
end
