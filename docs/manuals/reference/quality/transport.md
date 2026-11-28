@page fvq_transport Scalar transport, reactions and bed exchange

## Track amount in a changing cell

For a dissolved species in kg/m³, store the inventory as concentration C times its cell volume V. Across one internal step the conservative advection update obeys

**(VC) after = (VC) before + incoming mass − outgoing mass + applied source mass.**

Each edge flux is used with opposite signs by its two neighboring cells. Divide the updated inventory by the new volume to recover concentration. If every cell and inflow has the same C, the scalar balance reduces to the water-volume balance multiplied by C. This makes preservation of a uniform tracer under a changing free surface a particularly discriminating test.

First-order upwind takes the scalar value from the donor cell. It is bounded but progressively smears a front. The default Eulerian engine reconstructs a higher-order MUSCL flux and limits the correction to the low-order flux using Zalesak flux-corrected transport. The correction admitted on a shared face must satisfy local bounds for both adjacent cells. An optional horizontal diffusion operator and the implicit vertical diffusion solve exchange additional mass. Vertical diffusion across two unequal cells uses a common interface area and their individual volumes. See @ref FVQual::Transport::EulerianTransport.

@image html fvq_transport.svg "Translated square pulse at the final benchmark time. Concentration is dimensionless. Both schemes conserve mass, while the upwind pulse spreads farther." width=740px

## Reactions and settling

The [reaction-file grammar](../../../../include/fvqual/kinetics/reactionfile.h) accepts `[SPECIES]`, `[CONSTANTS]`, `[RATES]`, `[SETTLING]` and `[LIGHT]`. Species IDs are case sensitive. Declare species before allocating state and compile expressions against the registry. Numeric fields can include arithmetic without intervening whitespace, so a coefficient quoted per day can be written as `0.23/86400`. Rate expressions occupy the remainder of a line. Declare the spatial scope for every rate.

| Process | Numerical basis | Independent check |
|---|---|---|
| Water-column kinetics | Local concentration rate per second in every applicable water cell | A closed conservative A-to-B reaction must give equal and opposite mass changes |
| Surface or bed flux acting on water | Convert areal rate to volumetric tendency with exposed area divided by affected cell volume | Under the same areal flux, a thinner receiving layer changes concentration faster |
| Particulate settling | Species-specific downward velocity in m/s. An implicit surface-to-bed upwind sweep transfers mass between layers and optionally to an areal receiver | Water-column deposition and bed gain should cancel when summed on the same mass basis |
| Reaction integration | An operator-split local system of ordinary differential equations follows transport and settling. Embedded Cash–Karp RK45 adapts the reaction substeps | Check finite concentrations, expected stoichiometry and convergence with the model time step |

Benthic species are stocks per unit area. For the settling receiver, use the column's plan-polygon area to convert its areal stock to mass. On hypsographic columns, bank interception and bottom deposition enter the same aggregate store. The reaction evaluator also supports light-dependent rates. The declared optical coefficients and units must agree with the constituent concentrations used for attenuation. See @ref FVQual::Kinetics::ReactionNetwork and the [settling operator](../../../../src/transport/settling.cpp).

## Global ledger

At any saved time calculate **residual = inventory − initial inventory − net process amount**. For water, add source, structure, exterior-boundary and coupled inputs and subtract their outputs. Count paired internal transfers on both sides. For heat, also include signed surface terms. For a species, include signed settling and reaction amounts. The `*_in` and `*_out` exchange fields are positive magnitudes. Check gross values even when their difference is small. Report residuals both in physical units and on an inventory or throughput scale meaningful to the case. See the independent arithmetic in @ref fvq_operations and @ref fvq_start.

## Flux correction and horizontal dispersion

For oriented volumetric edge flux Q (m³/s), the low-order mass flux is Q times the upstream concentration. The high-order flux uses a reconstructed value at the face. Define the proposed correction as Fhigh − Flow. The scheme first obtains the low-order cell inventory. It then accumulates possible positive and negative corrections about each cell, compares these with the admissible concentration bounds in the new volume, and limits each face correction to what its donor and receiver can both admit. A shared correction enters two cells with opposite signs. This is the link between the Zalesak formulation and the FVQual implementation on moving layer volumes. [Flux assembly and limiter](../../../../src/transport/euleriantransport.cpp) · @ref fvq_quality_sources.

For constant horizontal diffusivity Kₕ, FVQual's low-order conductance on an internal edge is Kₕ L h̄/dₙ. Here L is edge length, h̄ is mean adjacent layer thickness and dₙ is the normal centroid separation. It subcycles with a bound of 0.45 V divided by the sum of the cell's edge conductances. On skewed meshes a weighted least-squares gradient supplies a nonorthogonal correction, with limiting to retain bounds. A homogeneous field should have zero flux even on an oblique mesh. A pulse can preserve total mass while having a wrong variance. Compare L1 error, peak, bounds and total mass under refinement. [Diffusion implementation](../../../../src/hydro/horizontaldiffusion.cpp) · [Mixed-mesh convergence tests](../../../../tests/test_meshqualification.cpp)
