@page fvq_reactions Reaction systems, settling and water-quality templates

## Turning a reaction deck into a local system

Declare `[SPECIES]` records as ID, units, initial value and optionally `BENTHIC`. Enter named coefficients under `[CONSTANTS]`. A `[RATES]` record has target species, scope (`WATER`, `SURFACE` or `BED`), and the remaining text as an expression. A `[SETTLING]` row names the suspended species, downward speed in m/s and optional bed receiver. A `[LIGHT]` row assigns a species-specific attenuation. Numeric fields support arithmetic without embedded spaces, for example `1/86400`. Species names must match exactly. Multiple laws acting on one target accumulate. [Parser](../../../../src/kinetics/reactionfile.cpp)

For water-column species j the local equation is dCⱼ/dt = sum of its volumetric rates, plus applicable surface and bed fluxes multiplied by exposed area divided by wet cell volume. An areal benthic state's rate remains on its own area basis. A single-layer column can be both surface and bed. Using the whole column depth to convert a surface rate when only the top cell receives it changes the integrated load upon layer refinement. The verification suite changes the number of layers while keeping an areal imposed flux fixed. [Scoped rate integration](../../../../src/kinetics/reactionnetwork.cpp) · [Scope and conservation tests](../../../../tests/test_reactionnetwork.cpp)

The compiled expressions are evaluated together as an ODE system in each affected cell. Transport and settling precede the reaction solve. FVQual uses explicit embedded Cash–Karp RK45 with local adaptive substeps and a target relative tolerance of 10⁻⁸ in the forward network. A high reaction rate can require many internal evaluations. Successful reaction substeps alone do not establish convergence of the full operator split. Repeat a run with a smaller maximum hydrodynamic step and compare both mass and timing.

**Code lineage.** The expression evaluator and ODE integrator are traceable to the author's OpenSWMM engine implementations. FVQual supplies reaction scoping, state registration, area/volume conversion and the reservoir driver. EPANET-MSX supplies a model for declarative multispecies kinetics. Its input grammar and network hydraulics differ from those of FVQual. @ref fvq_quality_sources.

## Three reusable native formulations

| Template | Balance or limit to test | Application detail |
|---|---|---|
| Water age | A parcel gains one day of age per elapsed day. The local age source is 1/86400 day per second | Advect and mix age as a scalar. Incoming water and a closed aging column provide different reference cases |
| First-order decay | For constant conditions and no transport, C(t) = C(0) exp(−kt) | The native template can include temperature correction and particulate settling. Separate conversion of per-day inputs to seconds from the empirical temperature dependency |
| Dissolved oxygen and eutrophication | Atmospheric reaeration at the surface, carbonaceous decay and nitrification in the water, and benthic oxygen demand at the bed | Optional algae and nutrient processes exchange material among pools. Test stoichiometric balances in a closed case before applying external nutrient loads |

These are native helpers for constructing reaction networks. The standalone composition author can express laws directly in a deck. In the A-to-B example the rate k A (1 + B/cref) appears with opposite signs, so its sum across both species is zero even though the boundary can add mass. @ref fvq_experiment shows the effect of changing k. [Template definitions](../../../../include/fvqual/kinetics/templates.h) · [Template tests](../../../../tests/test_templates.cpp)

## Settling and bed handoff

An implicit downwind-in-depth sweep processes cells surface first, using the updated donor concentration. For a cell with volume V, incoming settled amount M from above, old concentration C and downward settling speed w, its new concentration is (VC + M)/(V + Δt w Atop). The amount passed to the cell below is Δt w Abottom Cnew. On a narrowing cell Δt w (Atop − Abottom) Cnew reaches the projected banks. Sum bank interception and bottom outflow into the column bed store if a receiver was declared. Divide by plan area for an areal stock. Without a receiver, deposited material leaves the tracked water-column system. This is species-specific vertical motion, separate from the water continuity flux.

For a prismatic 1 m layer with no input, w = 0.001 m/s and Δt = 100 s, the update leaves 1/1.1 of its starting concentration. The remaining mass exits through the bottom in that step. This example checks the discrete scheme, rather than imposing an assumption of exponential decay. [Settling implementation](../../../../src/transport/settling.cpp) · [Combined water and bed balance tests](../../../../tests/test_settling.cpp)
