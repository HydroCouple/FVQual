@page fvq_quality_ref_ch1_overview Chapter 1: Overview

@tableofcontents

This volume documents how FVQual computes temperature and the concentrations of dissolved and
particulate constituents in a reservoir or lake: what is transported, which processes change it,
the equations the code solves, the discrete form and order in which it solves them, the
coefficients a user can set, and the evidence that each part behaves as stated. The flow field
that carries the constituents, the equation of state that turns temperature into density, and the
vertical mixing coefficients are computed by the hydrodynamic model and are documented in the
@ref fvq_hydrodynamics_reference_manual. The input syntax is in the
@ref fvq_engine_ch2_input_file "Engine Manual, Chapter 2".

## 1.1 What FVQual tracks

FVQual stores every transported quantity as a **species**: a named field with one value per cell
of the layered mesh. A cell is one sigma layer of one horizontal mesh face (a **column**). The
species registry is the single list of names; the index of a species in it is the identity used by
transport, settling, reactions and output. Heat is not a special case: water temperature is a
species, it is advected and diffused by the same kernels as a tracer, and a rate law may refer to it
by name. Water age, when registered, is a species of the same kind.

The registry distinguishes five kinds (`State::SpeciesKind`):

| Kind | How it is registered | Stored value | Transported | Notes |
| --- | --- | --- | --- | --- |
| Temperature | Always, first, by the component (`__TEMPERATURE__`) | °C | yes | Feeds the equation of state; heat inventory is \f$\rho_0 c_p T V\f$ |
| Pollutant | `conservative_species` argument (units kg/m³), a `[SPECIES]` deck row without `BENTHIC`, species named by `recorded_inflows` | concentration in the declared units | yes | The ordinary dissolved or suspended constituent |
| MsxBenthic | A `[SPECIES]` deck row with `BENTHIC`, or a template's benthic receiver | mass per unit bed interface area, the plan area on a prismatic column (for example g/m²) | no | Held in the bottom cell of each column; see @ref fvq_quality_ref_ch6_settling |
| Age | `WaterAgeTemplate` or `fvq_sim_add_age` (C API), id `__AGE__` | days | yes | Not available from a composition document |
| MsxBulk | Reserved | — | yes | No code path registers it in this version |

A species identifier from a composition or deck must consist of letters, digits, `_` and `-`, and
must not collide with an output item (`temperature`, `eta`, `water_depth`, `velocity_x`,
`velocity_y`, `cell_volume`, `water_volume`, `heat_inventory`, `accepted_water`, `accepted_heat`) or
start with `inventory_`, `accepted_`, `budget_` or `__hc_`; otherwise initialization stops with
`species identifier is unsafe or collides with a reservoir output: <id>`. A hyphenated id is legal
as a species, and may be a law's target, but cannot be written in a rate expression, where `-` is
subtraction; compiling refuses a law that writes one with
`rate law for '<id>' writes species '<species>', but '-' in a rate law is subtraction; rename the species (for example '<species with _>')`
(@ref fvq_quality_ref_ch7_reactions).

Species values are stored species-major: all cells of one species are contiguous, which is the
layout the transport loop and the reaction integrator sweep. Each species has a uniform initial
value from its declaration, except temperature, which `initial_temperature_c` sets as one value, a
surface-to-bed profile of one value per layer, or one value per cell (face-major).

## 1.2 Heat as a constituent

Temperature \f$T\f$ (°C) is transported in degrees, and heat is accounted in joules relative to
0 °C:

\f[ E = \rho_0 \, c_p \sum_{\mathrm{cells}} T_i V_i , \f]

where \f$\rho_0\f$ is the Boussinesq reference density (kg/m³, `InternalModeOptions.referenceDensity`,
default 1,000), \f$c_p\f$ the specific heat of water (J/(kg·K), `InternalModeOptions.heatCapacity`,
default 4,186) and \f$V_i\f$ the volume of cell \f$i\f$ (m³). Neither constant can be changed from a
composition document; the C API exposes both through `FVQ_Options`. Using \f$\rho_0\f$ rather than the
local density \f$\rho(T, S)\f$ keeps the heat inventory linear in temperature, so the transport
operator conserves heat exactly when it conserves \f$\sum T_i V_i\f$.

A worked figure fixes the scale. A net input of 100 W/m² over 200 m² for 60 s adds
\f$1.2 \times 10^{6}\f$ J. Spread over a well-mixed 1,000 m³ the temperature rises by
\f$1.2\times 10^{6} / (1000 \times 4186 \times 1000) = 2.87 \times 10^{-4}\f$ °C. In a stratified
basin the same energy stays mostly in the surface layer, so the surface warms far more than this
mixed value.

Heat enters and leaves through four paths: the surface energy exchange with the atmosphere
(@ref fvq_quality_ref_ch2_surface_heat), shortwave radiation absorbed below the surface
(@ref fvq_quality_ref_ch3_light), the temperature carried by inflows, withdrawals, transfers and open
boundaries (@ref fvq_quality_ref_ch5_transport), and any rate law written for `__TEMPERATURE__`. There
is no conduction to or from the bed sediment and no ice. How these terms are assembled in one column
is the subject of @ref fvq_quality_ref_ch4_thermal_column.

## 1.3 Coupling to the hydrodynamics

FVQual is mode-split: a two-dimensional external mode advances the free surface on a short
substep, and the three-dimensional internal mode advances velocity, layer geometry and the species on
the internal step \f$\Delta t\f$. Constituents are transported on the volume fluxes the internal
mode reconciles with the external mode, not on velocities: the layer fluxes through each edge sum to
the volume the external mode moved through it, and the vertical flux is diagnosed from continuity so
that it vanishes at the free surface. Under those fluxes the cell-volume change of a step equals the
net volume flux, which is what lets a uniform tracer stay uniform while the surface moves
(@ref fvq_transport "Section 5.4").

The coupling runs both ways. Temperature and the optional salinity species set density through the
equation of state; density sets the baroclinic pressure gradient, the stratification that damps
vertical mixing, and the placement of plunging inflows and selective withdrawals. A rate law that
changes temperature therefore changes the next step's flow. The mechanics are in the
@ref fvq_hydrodynamics_reference_manual.

What the quality side assumes from the hydrodynamics:

- every column is wet for the whole run (the internal mode refuses a dry column at initialization:
  `column <c> is dry; the internal mode requires every column to be wet ...`);
- the vertical eddy diffusivity \f$K_z\f$ at each interior interface, from Richardson-number damping
  or the optional k–ε closure, computed once at the start of the step and shared by every species;
- the layer and vertical volume fluxes and the old and new cell volumes of the step;
- the placement weights of every source, recomputed each step against the current density.

## 1.4 The order of operations in an internal step

`InternalModeSolver::step` advances one internal step \f$\Delta t\f$ in this order. Steps 1–9 are
hydrodynamic and set up the quantities the quality steps 10–14 consume.

1. **Operation controls.** Scheduled values (source discharges and compositions, structure
   openings, meteorology records, boundary values) whose knot time has been reached are applied.
   `InternalModeSolver::advance` never lets a step cross a knot, so each schedule is held constant
   through a step.
2. **Density** is recomputed from temperature (and salinity).
3. **Forcing placement.** Internal transfers, outlet groups and structures are rated, and every
   source is distributed over the layers of its column against the current density.
4. **Withdrawal limit.** If \f$\Delta t\f$ exceeds the gross-withdrawal limit of
   @ref fvq_quality_ref_ch5_transport "Section 5.11", the step is split.
5. **Wind stress** per column, from meteorology when it is enabled.
6. **Density, vertical mixing and baroclinic pressure** for the step.
7. **External mode** subcycle; structure releases and open-boundary volumes are taken as the means
   over the subcycle and the sources are redistributed.
8. **Internal momentum**, new layer geometry from the new free surface, and mode adjustment.
9. **Layer fluxes** reconciled with the external transport, and the vertical flux diagnosed from
   continuity.
10. **Transport**, species by species: transfer compositions, open-boundary compositions, source
    loads, advection (upwind or MUSCL with flux correction), horizontal diffusion, implicit vertical
    diffusion (@ref fvq_quality_ref_ch5_transport).
11. **Surface heat** on temperature: the surface exchange evaluated at the just-transported surface
    temperature, the penetrating shortwave absorbed layer by layer, and the shortwave reaching the
    bed (@ref fvq_quality_ref_ch4_thermal_column).
12. **Settling** of particulate species and the handoff to benthic receivers
    (@ref fvq_quality_ref_ch6_settling).
13. **Reactions**: cell depths, the light field when a rate law reads `__LIGHT__`, then the
    reaction ODE system integrated in every cell (@ref fvq_quality_ref_ch7_reactions,
    @ref fvq_quality_ref_ch8_integration).
14. **Density** is recomputed from the reacted temperature, and the clock advances.

Each operator acts on the result of the previous one: this is first-order (Lie) operator splitting.
The splitting error is \f$O(\Delta t)\f$. It is not controlled by any tolerance; it is reduced only
by a smaller internal step, which `maximum_time_step_s` caps (default 300 s). Two orderings are
deliberate and matter for results: settling precedes the reactions, so a bed rate law acts on
material that arrived in the same step; and the reactions precede the final density update, so a
reaction that heats water changes the pressure gradient of the next step rather than none.

The component drives this loop once per coupling interval. `FVQualComponent::update` applies any
`reaction_constants` override, reads the air-temperature input or series, and then either advances
the solver by `coupling_interval_s` (capped at the end time), or applies the next recorded or live
inflow frame, which advances the solver over that frame's interval. Within the interval the internal
step is the smallest of the stability limit, the time to the end of the interval and the time to the
next operation knot.

## 1.5 Inventories and the process ledger

Every transported species is conserved by construction except where a process is meant to change
its total: sources and withdrawals, open boundaries, coupled inflows, internal transfers (which
cancel in the total), settling, reactions, and, for heat, the surface exchange. FVQual keeps a
cumulative ledger of each since initialization (`ProcessBudget`), and the residual

\f[ R = M(t) - M(0) - \sum_{o} \left(M^{\mathrm{in}}_{o} - M^{\mathrm{out}}_{o}\right) - M_{\mathrm{settling}} - M_{\mathrm{reaction}} - \frac{1}{\rho_0 c_p}\sum_j Q_j \f]

closes to round-off when the operators are behaving. Here \f$M\f$ is the volume-weighted inventory
(concentration × m³, or mass per area × m² for a benthic species), \f$o\f$ runs over the five
origins (source, structure, boundary, coupled, transfer) and \f$Q_j\f$ are the six surface heat terms
in joules (temperature only). The ledger is published as the `budget_*` outputs; the arithmetic, the
unit scaling and the tests are in @ref fvq_quality_ref_ch5_transport "Section 5.12" and the reports in
@ref fvq_engine_ch4_reports.

## 1.6 Conventions and symbols

All quantities are SI: seconds, metres, kilograms (or grams where a deck declares them), joules and
watts. Fluxes of energy are W/m² positive into the water. Vertical fluxes are positive upward;
layer index \f$k = 0\f$ is the surface layer and \f$k = L-1\f$ the bed layer of a column with
\f$L\f$ layers; interface \f$k\f$ is the top of layer \f$k\f$, so interface 0 is the free surface and
interface \f$L\f$ the bed. Rate coefficients in decks are per second; FVQual converts nothing in a
rate law (a coefficient quoted per day is written `0.23/86400`). The templates of
@ref fvq_quality_ref_ch9_templates take per-day inputs and convert them.

The symbols used across this volume:

| Symbol | Meaning | Units |
| --- | --- | --- |
| \f$C_i\f$ | Concentration (or temperature) in cell \f$i\f$ | species units (°C for temperature) |
| \f$V_i, V_i^{n}, V_i^{n+1}\f$ | Cell volume; at the start and end of a step | m³ |
| \f$h_i\f$ | Cell (layer) thickness | m |
| \f$A_{k}\f$ | Area of interface \f$k\f$ of a column (plan area for a prismatic column) | m² |
| \f$A_c\f$ | Plan area of column \f$c\f$ (area of the mesh face) | m² |
| \f$\Delta t\f$ | Internal time step | s |
| \f$F_e\f$, \f$F_k\f$ | Volume flux through an edge layer, through interface \f$k\f$ (positive upward) | m³/s |
| \f$\rho_0\f$, \f$c_p\f$ | Reference density, specific heat of water | kg/m³, J/(kg·K) |
| \f$T_s, T_a, T_d\f$ | Surface water, air and dew-point temperature | °C |
| \f$S\f$, \f$\alpha_{\mathrm{sw}}\f$, \f$\beta\f$ | Incident shortwave, albedo, fraction absorbed at the surface | W/m², –, – |
| \f$I_k\f$, \f$\bar I_i\f$ | Irradiance at interface \f$k\f$; layer-mean irradiance of cell \f$i\f$ | W/m² |
| \f$\gamma_i\f$, \f$\tau_i\f$ | Attenuation coefficient and optical depth \f$\gamma_i h_i\f$ of cell \f$i\f$ | 1/m, – |
| \f$K_z\f$, \f$K_h\f$ | Vertical and horizontal eddy diffusivity | m²/s |
| \f$w_s\f$ | Settling velocity of a species, downward | m/s |
| \f$r_j\f$ | Rate law of species \f$j\f$ | species units per s (per area for scoped laws) |
| \f$\varepsilon\f$ | Relative tolerance of the reaction integrator | – |

Symbols used in one chapter only are defined there.

## 1.7 How this volume is organized

- @ref fvq_quality_ref_ch2_surface_heat — the bulk surface energy balance and how meteorology enters.
- @ref fvq_quality_ref_ch3_light — the Beer–Lambert march for the heating field and for the
  irradiance rate laws read.
- @ref fvq_quality_ref_ch4_thermal_column — how the heat terms change cell temperature, the heat
  ledger and audit, and the controlled single-column experiment.
- @ref fvq_quality_ref_ch5_transport — advection, diffusion, loads, time-step limits and mass
  accounting for every transported species.
- @ref fvq_quality_ref_ch6_settling — the implicit settling sweep and the benthic handoff.
- @ref fvq_quality_ref_ch7_reactions — rate laws, scopes, derived fields and the expression language.
- @ref fvq_quality_ref_ch8_integration — the adaptive Cash–Karp integrator and its failure modes.
- @ref fvq_quality_ref_ch9_templates — the water-age, decay and dissolved-oxygen builders.
- @ref fvq_quality_ref_ch10_derivatives — derivatives of species and temperature with respect to
  initial states and parameters.
- @ref fvq_quality_ref_references — the literature the code follows.

## 1.8 Source map

| Step | File | Function |
| --- | --- | --- |
| Species registry and kinds | `include/fvqual/state/speciesregistry.h`, `src/state/speciesregistry.cpp` | `SpeciesRegistry::add`, `SpeciesRegistry::addTemperature`, `SpeciesRegistry::addAge` |
| Species storage and inventories | `src/state/statestore.cpp` | `StateStore::totalMass` |
| Registration from a composition | `src/component/fvqualcomponent.cpp` | `FVQualComponent::registerConfiguredSpecies` |
| The internal step | `src/hydro/internalmode.cpp` | `InternalModeSolver::step`, `InternalModeSolver::advance` |
| Operation schedules | `src/hydro/internalmode.cpp` | `InternalModeSolver::applyOperationControls`, `InternalModeSolver::nextOperationTime` |
| Coupling interval | `src/component/fvqualcomponent.cpp` | `FVQualComponent::update` |
| Process ledger | `include/fvqual/hydro/processbudget.h`, `src/forcing/operationsconfiguration.cpp` | `InternalModeSolver::scalarBudgetResidual`, `processBudgetValues` |
