@page fvq_external External flow, time stepping and boundaries

## Governing balance

On a prismatic bed the depth-integrated water balance is ∂H/∂t + div(Hu) = q, where u is depth-mean horizontal velocity in m/s and q is a water source per horizontal area in m/s. Normal to an edge, the homogeneous shallow-water volume flux per metre is H uₙ and the normal momentum flux is H uₙ² + gH²/2. Tangential momentum crosses with H uₙ uₜ. Bed slope, forcing and resistance enter the momentum balance. For depth-dependent storage the cell update uses the stage–volume relation in @ref fvq_storage.

The cell-volume update adds the signed time-integrated external sources and subtracts net outward edge volume. An interior-edge contribution enters the two neighboring cell budgets with equal magnitude and opposite signs. This same volume must later pass through the sum of the three-dimensional layer fluxes. The lateral boundary volume and constituent load can therefore be audited separately.

## One external substep

1. Reconstruct wet depth from stage and the higher of the neighboring bed elevations. For left and right states use max(0, η − max(bL,bR)). Pair the flux with its matching bed-pressure correction. The test is a constant free surface over an irregular bed with initially zero velocity.
2. Rotate momentum into normal and tangential components. Use HLLC wave estimates and dry-front branches to obtain one intercell flux. A wall or open edge first provides a ghost state. Sum the signed fluxes about each face and include column sources.
3. Apply forcing and semi-implicit bed resistance. Wet/dry handling protects the external water state. If a modeled 3D column would dry, inspect domain support and withdrawal rates before treating that scenario as an ordinary layered run.

For a wet prismatic column, its wave-speed sum is the sum of L(|uₙ| + √(gH)) over its edges, where L is edge length. The requested global step uses the smallest area-to-wave-speed-sum ratio times the Courant number. In a narrowing basin the code can reduce the holding area using V/H. A minimum-step clamp can exceed a requested CFL limit. Examine the clamp diagnostic if time refinement changes a result unexpectedly. [Flux and stable-step implementation](../../../../src/hydro/barotropicsolver.cpp)

## Characteristic boundary values

Let the normal point outward. In the subcritical branch the outgoing invariant is R = uₙ + 2√(gH). A prescribed stage gives boundary depth Hᵦ = ηᵦ − b and corresponding velocity R − 2√(gHᵦ). A supercritical outward flow extrapolates the interior state. A prescribed inward discharge per width qᵢ > 0 gives uᵦ = −qᵢ/Hᵦ. The subcritical branch solves −qᵢ/Hᵦ + 2√(gHᵦ) = R by bisection. A supplied supercritical depth sets both variables. A reflective wall reverses the normal velocity. A transmissive condition copies the interior state. Use upstream stage and discharge together only in a regime that admits both pieces of information.

**Verification and lineage.** The hydrostatic reconstruction follows Audusse et al.; the HLLC contact restoration belongs to the Toro–Spruce–Speares family. FVQual supplies the mixed mesh, ghost-state rules, wet/dry branches and time integration. The lake-at-rest test isolates balance, the seiche tests phase speed, and a manufactured MacDonald profile exercises friction and bed slope under flow. A small global volume residual alone establishes none of those momentum properties. @ref fvq_flow_sources. [External tests](../../../../tests/test_barotropic.cpp) · [Boundary tests](../../../../tests/test_openboundaries.cpp) · [Steady-profile tests](../../../../tests/test_macdonald.cpp)
