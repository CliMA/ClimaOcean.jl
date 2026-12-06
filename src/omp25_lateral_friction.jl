#####
##### The lateral friction of GFDL's OM4 at 1/4ᵒ
#####

"""
    OMp25Closure{FT}

The horizontal viscosity of the 1/4ᵒ GFDL OM4 ocean ([Adcroft et al. (2019)](@cite adcroft2019gfdl)): a Laplacian and
a biharmonic viscosity, each the larger of a Smagorinsky and a static velocity-scale viscosity. The Laplacian part
is switched off where the first baroclinic deformation radius is resolved. It acts on momentum only.
"""
struct OMp25Closure{FT} <: AbstractScalarDiffusivity{ExplicitTimeDiscretization, HorizontalFormulation, 2}
    C₂ :: FT
    u₂ :: FT
    C₄ :: FT
    u₄ :: FT
end

"""
    OMp25Closure(FT = Oceananigans.defaults.FloatType; C₂ = 0.15, u₂ = 0.01, C₄ = 0.06, u₄ = 0.01)

The OM4 lateral friction with Laplacian viscosity ``ν₂ = F₂ \\max(C₂ Δ² |D|, u₂ Δ)`` and biharmonic viscosity
``ν₄ = \\max(C₄ Δ⁴ |D|, u₄ Δ³)``, where ``Δ`` is the smaller horizontal grid spacing, ``|D|`` the magnitude of the
horizontal tension and shear strain, and ``F₂ = 1 / (1 + (L_d / Δ̃)⁴ / 4)`` with ``L_d = ∫ N dz / (π |f|)`` the first
baroclinic deformation radius and ``Δ̃`` the root-mean-square grid spacing. The velocity scales `u₂`, `u₄` are in
m s⁻¹.
"""
OMp25Closure(FT = Oceananigans.defaults.FloatType; C₂ = 0.15, u₂ = 0.01, C₄ = 0.06, u₄ = 0.01) =
    OMp25Closure{FT}(convert(FT, C₂), convert(FT, u₂), convert(FT, C₄), convert(FT, u₄))

Base.summary(closure::OMp25Closure) =
    string("OMp25Closure(C₂=", prettysummary(closure.C₂), ", u₂=", prettysummary(closure.u₂),
           ", C₄=", prettysummary(closure.C₄), ", u₄=", prettysummary(closure.u₄), ")")

Oceananigans.TurbulenceClosures.build_closure_fields(grid, clock, tracer_names, bcs, ::OMp25Closure) =
    (; ν₂ = CenterField(grid), ν₄ = CenterField(grid), Ld = Field{Center, Center, Nothing}(grid))

@inline Oceananigans.TurbulenceClosures.viscosity(::OMp25Closure, K) = K.ν₂
@inline Oceananigans.TurbulenceClosures.diffusivity(::OMp25Closure, K, ::Val{id}) where id = K.ν₂

function Oceananigans.TurbulenceClosures.compute_closure_fields!(K, closure::OMp25Closure, model; parameters = :xyz)
    grid = model.grid
    arch = architecture(grid)

    launch!(arch, grid, surface_kernel_parameters(grid), _compute_deformation_radius!,
            K.Ld, grid, buoyancy_force(model), buoyancy_tracers(model), model.coriolis)

    launch!(arch, grid, parameters, _compute_omp25_viscosities!, K.ν₂, K.ν₄, K.Ld, grid, closure, model.velocities)

    return nothing
end

@inline buoyancy_frequencyᶜᶜᶠ(i, j, k, grid, buoyancy, tracers) =
    ifelse(peripheral_node(i, j, k, grid, Center(), Center(), Face()), zero(grid),
           sqrt(max(0, ∂z_b(i, j, k, grid, buoyancy, tracers))))

@kernel function _compute_deformation_radius!(Ld, grid, buoyancy, tracers, coriolis)
    i, j = @index(Global, NTuple)

    ∫N = zero(grid)
    for k in 2:size(grid, 3)
        ∫N += buoyancy_frequencyᶜᶜᶠ(i, j, k, grid, buoyancy, tracers) * Δzᶜᶜᶠ(i, j, k, grid)
    end

    f = ℑxyᶜᶜᵃ(i, j, 1, grid, fᶠᶠᵃ, coriolis)
    # unstratified columns have Ld = 0 even on the equator, where 0 / |f| would be NaN
    @inbounds Ld[i, j, 1] = ifelse(∫N == 0, zero(grid), ∫N / π / abs(f))
end

@inline horizontal_tensionᶜᶜᶜ(i, j, k, grid, u, v) = ∂xᶜᶜᶜ(i, j, k, grid, u) - ∂yᶜᶜᶜ(i, j, k, grid, v)
@inline horizontal_shearᶠᶠᶜ(i, j, k, grid, u, v) = ∂xᶠᶠᶜ(i, j, k, grid, v) + ∂yᶠᶠᶜ(i, j, k, grid, u)

@kernel function _compute_omp25_viscosities!(ν₂, ν₄, Ld, grid, closure, velocities)
    i, j, k = @index(Global, NTuple)
    u, v = velocities.u, velocities.v

    Δ = min(Δxᶜᶜᶜ(i, j, k, grid), Δyᶜᶜᶜ(i, j, k, grid))
    Δ̃ = sqrt((Δxᶜᶜᶜ(i, j, k, grid)^2 + Δyᶜᶜᶜ(i, j, k, grid)^2) / 2)

    Dₜ = horizontal_tensionᶜᶜᶜ(i, j, k, grid, u, v)
    Dₛ = ℑxyᶜᶜᵃ(i, j, k, grid, horizontal_shearᶠᶠᶜ, u, v)
    D = sqrt(Dₜ^2 + Dₛ^2)

    Rd = @inbounds Ld[i, j, 1] / Δ̃
    F₂ = 1 / (1 + Rd^4 / 4)

    @inbounds ν₂[i, j, k] = F₂ * max(closure.C₂ * Δ^2 * D, closure.u₂ * Δ)
    @inbounds ν₄[i, j, k] = max(closure.C₄ * Δ^4 * D, closure.u₄ * Δ^3)
end

#####
##### Momentum fluxes: Laplacian minus biharmonic stress, the viscosities interpolated to the stress locations
#####

const OMP = OMp25Closure

@inline Oceananigans.TurbulenceClosures.viscous_flux_ux(i, j, k, grid, ::OMP, K, clock, fields, buoyancy) =
    @inbounds (- K.ν₂[i, j, k] * div_xyᶜᶜᶜ(i, j, k, grid, fields.u, fields.v)
               + K.ν₄[i, j, k] * δ★ᶜᶜᶜ(i, j, k, grid, fields.u, fields.v))

@inline Oceananigans.TurbulenceClosures.viscous_flux_vy(i, j, k, grid, ::OMP, K, clock, fields, buoyancy) =
    @inbounds (- K.ν₂[i, j, k] * div_xyᶜᶜᶜ(i, j, k, grid, fields.u, fields.v)
               + K.ν₄[i, j, k] * δ★ᶜᶜᶜ(i, j, k, grid, fields.u, fields.v))

@inline Oceananigans.TurbulenceClosures.viscous_flux_vx(i, j, k, grid, ::OMP, K, clock, fields, buoyancy) =
    (- ℑxyᶠᶠᵃ(i, j, k, grid, K.ν₂) * ζ₃ᶠᶠᶜ(i, j, k, grid, fields.u, fields.v)
     + ℑxyᶠᶠᵃ(i, j, k, grid, K.ν₄) * ζ★ᶠᶠᶜ(i, j, k, grid, fields.u, fields.v))

@inline Oceananigans.TurbulenceClosures.viscous_flux_uy(i, j, k, grid, ::OMP, K, clock, fields, buoyancy) =
    (+ ℑxyᶠᶠᵃ(i, j, k, grid, K.ν₂) * ζ₃ᶠᶠᶜ(i, j, k, grid, fields.u, fields.v)
     - ℑxyᶠᶠᵃ(i, j, k, grid, K.ν₄) * ζ★ᶠᶠᶜ(i, j, k, grid, fields.u, fields.v))

@inline Oceananigans.TurbulenceClosures.diffusive_flux_x(i, j, k, grid, ::OMP, K, ::Val{id}, c, clock, fields, buoyancy) where id = zero(grid)
@inline Oceananigans.TurbulenceClosures.diffusive_flux_y(i, j, k, grid, ::OMP, K, ::Val{id}, c, clock, fields, buoyancy) where id = zero(grid)
@inline Oceananigans.TurbulenceClosures.diffusive_flux_z(i, j, k, grid, ::OMP, K, ::Val{id}, c, clock, fields, buoyancy) where id = zero(grid)
