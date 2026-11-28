@page fvq_hydro Geometry, hydrodynamics and heat

## The moving control volume

One horizontal face is one column. With bed elevation b, surface elevation η and depth H = η − b, an internal normalized interface s lies at z = η − sH. Internal s increases from zero at the surface to one at the bed. For a prismatic column with plan area A, the cell between consecutive interfaces has volume A H Δs. A hypsographic column instead uses the storage curve to obtain volume between elevations. Use the actual cell volume and shared wet interface area when calculating inventory or diffusive exchange. See @ref FVQual::Mesh::LayeredMesh and @ref fvq_geometry.

## The split step

| Stage | What advances | Consistency check |
|---|---|---|
| Density and pressure | The equation of state evaluates density from model constituents. The hydrostatic closure integrates the density anomaly above each elevation for the internal pressure gradient | A horizontal uniform density profile above a sloping bed should produce negligible spurious flow |
| External subcycles | The barotropic solver advances depth and horizontal transport in shorter steps limited by the fast surface wave | Integrate each edge's signed transported volume across all subcycles |
| Internal momentum and geometry | Layer momentum supplies shear. Replace its depth mean with the external-mode velocity, update layer geometry and adjust layer fluxes | The sum of layer fluxes across an edge must reproduce the subcycled transport |
| Vertical continuity and transport | Diagnose vertical flux from cell volume change and horizontal flux divergence, then advance scalars on those fluxes | With consistent loads, a spatially uniform tracer stays uniform as cells expand or shrink |

The external system advances conserved depth and horizontal momentum with an edge-normal HLLC Riemann flux. Hydrostatic reconstruction balances the bed force with pressure across a step. A semi-implicit Manning term damps bed momentum. The gravity-wave scale is √(gH), so a deep basin can require many external substeps per internal update. The external solver's wet/dry benchmark applies to the depth-averaged system. The documented imported 3D reservoir workflows assume wet columns. See @ref FVQual::Hydro::BarotropicSolver and @ref FVQual::Hydro::InternalModeSolver.

In the internal mode the Boussinesq pressure anomaly at depth z is proportional to the vertical integral of (ρ − ρ₀) from z to η. The external mode already supplies the free-surface pressure gradient. Evaluating neighboring columns at a shared physical elevation reduces false accelerations caused by sloping sigma surfaces. Vertical velocity is diagnosed from continuity. Applications dominated by non-hydrostatic plume or overturning accelerations fall outside this pressure formulation. See @ref FVQual::Hydro::IPressureClosure.

@image html fvq_seiches.svg "Closed-end oscillations in two separate analytical benchmark basins. The horizontal axes show how the surface and density-interface wave timescales differ." width=740px

## Thermal stratification and mixing

Freshwater density reaches a maximum near 4 °C. A warm surface over a cool deep layer usually stabilizes the summer water column. Default Richardson-dependent mixing reduces vertical exchange under stable stratification and retains background viscosity and diffusivity. An optional k–ε closure has separate configuration and verification. The implicit vertical column solve permits thin layers without the explicit vertical diffusion timestep restriction. Horizontal transport and the external wave still constrain time integration.

Surface energy exchange includes incoming longwave, back radiation, latent and sensible heat, and absorbed solar radiation. The penetrating fraction of shortwave attenuates through the column. On depth-varying areas the relevant quantity is the difference between power crossing successive interfaces, in watts. Surface and bed geometry affect where that energy enters storage. Wind also applies momentum and can redistribute heat vertically even with weak scalar diffusion. The latent term in the operations model changes heat inventory without an evaporation water-volume sink.

For diagnosis, compare whole-waterbody heat content (J relative to 0 °C), depth-resolved temperature and the signed surface heat ledger. Excellent heat closure can coexist with excessive deep warming if the mixing or circulation carries the energy to the wrong depth. See @ref fvq_verification and the [heat budget implementation](../../../../src/hydro/heatbudget.cpp).

## Reconcile the two modes on an interior face

Let Qext be the edge volume actually moved during the external subcycles divided by their accumulated interval. Let qₖ be the flux calculated from the adjacent layer velocities, mean layer thickness hₖ and edge length. FVQual applies the correction

**qₖ,adjusted = qₖ + (Qext − sum of q) × hₖ / (sum of h).**

For a face with raw layer fluxes 0.04 and 0.02 m³/s, equal thicknesses, and an external mean of 0.08 m³/s, the adjusted fluxes are 0.05 and 0.03 m³/s. The sum now matches the external transport while retaining vertical shear. A scalar crossing this face uses these same adjusted fluxes. Starting at an impermeable bed, FVQual works upward from each moving cell's volume change, source and horizontal divergence to diagnose vertical exchange. A residual at the surface exposes an inconsistency in that reconstruction. [Layer flux and vertical continuity](../../../../src/hydro/internalmode.cpp) · [Rest, seiche and tracer tests](../../../../tests/test_internalmode.cpp)
