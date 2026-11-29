@page fvq_hydro_ref_ch1_overview Chapter 1: Overview of the Hydrodynamic Model

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

This chapter states what FVQual's hydrodynamic model solves, which variables it carries, how the
work of one time step is divided between a fast depth-averaged solver and a slow three-dimensional
solver, and the exact order in which the code performs that work. It also describes how a step is
subdivided, how a coupling interval is advanced, how the whole hydrodynamic state is saved and
restored, and which inputs reach the hydrodynamics. The later chapters take each part in turn.

## 1.1 What the model solves

FVQual solves the three-dimensional, hydrostatic, Boussinesq equations of motion for a
free-surface water body: conservation of water volume, two horizontal momentum equations, a
hydrostatic vertical momentum balance, and an equation of state that makes density a function of
temperature (and, where configured, salinity). The vertical velocity is not a prognostic variable;
it is diagnosed from continuity. Chapter 2 writes out the continuous equations.

The horizontal domain is an unstructured mesh of triangles, strictly convex quadrilaterals and other
simple polygons. Every mesh face is the plan footprint of one **water column**, and every column is
divided into the same number \f$K\f$ of terrain-following **sigma layers** whose interfaces move
with the free surface. A **cell** is one layer of one column. The layer count never changes during a
run; only the interface elevations do (Chapter 9).

FVQual is built for the problems a laterally averaged reservoir model such as CE-QUAL-W2 addresses
— thermal stratification, wind setup and mixing, plunging inflows, selective withdrawal, basin-scale
internal seiches — on a mesh that resolves lateral structure. It is not a model of rapidly varied,
non-hydrostatic flow: nonlinear internal solitons, Kelvin–Helmholtz billows, bubble plumes and
near-field jet mixing are outside the hydrostatic pressure formulation
(@ref fvq_hydro_ref_ch5_internal_mode "Chapter 5").

## 1.2 State variables

| Variable | Where it lives | Symbol | Units | Stored in |
|---|---|---|---|---|
| Free-surface elevation | column | \f$\eta_i\f$ | m (positive up) | `BarotropicSolver::surfaceElevation()`, `StateStore::eta` |
| Water depth at the column's bed | column | \f$H_i = \eta_i - b_i\f$ | m | `BarotropicSolver::depth()`, `LayeredMesh::columnDepth()` |
| Depth-averaged velocity | column | \f$\bar u_i, \bar v_i\f$ | m/s | `BarotropicSolver::velocityX/Y()`, `StateStore::ubar/vbar` |
| Depth-integrated momentum | column | \f$H\bar u, H\bar v\f$ | m²/s | private to the external solver |
| Horizontal velocity | cell | \f$u_{i,k}, v_{i,k}\f$ | m/s | `StateStore::u`, `StateStore::v` |
| Density | cell | \f$\rho_{i,k}\f$ | kg/m³ | `StateStore::density` |
| Temperature and constituents | cell | \f$T_{i,k}, C_{i,k}\f$ | °C, species units | `StateStore::species` |
| Interface elevation | interface | \f$z_{i,k}\f$ | m | `LayeredMesh::interfaceZ()` |
| Layer thickness, cell volume | cell | \f$\Delta z_{i,k}, V_{i,k}\f$ | m, m³ | `LayeredMesh::thickness()`, `cellVolume()` |
| Grid-relative vertical volume flux per plan area | interface | \f$\omega_{i,k}\f$ | m/s (positive up) | `InternalModeSolver::verticalFlux()` |
| Vertical eddy viscosity and diffusivity | interface | \f$\nu_{i,k}, K_{i,k}\f$ | m²/s | `eddyViscosity()`, `eddyDiffusivity()` |
| Layer volume flux through an edge | edge × layer | \f$q_{e,k}\f$ | m³/s | private (`m_edgeLayerFlux`) |
| Turbulent kinetic energy and dissipation (optional closure) | interface | \f$k, \varepsilon\f$ | m²/s², m²/s³ | `TurbulenceClosure::tke()`, `dissipation()` |

Here \f$i\f$ indexes columns (mesh faces), \f$k = 0, \dots, K-1\f$ indexes layers from the surface
down for cell quantities, and \f$k = 0, \dots, K\f$ indexes interfaces for interface quantities,
as the code does: interface \f$k\f$ is the top of layer \f$k\f$, interface 0 is the free surface and
interface \f$K\f$ is the bed. \f$e\f$ indexes mesh edges and \f$b_i\f$ is the bed elevation of column
\f$i\f$ (m). In the code the cell index is `column * layerCount + k` (Chapter 3).

The `StateStore` also allocates per-interface arrays `w`, `kz` and `km`. The internal-mode solver does
not write them: the diagnosed vertical flux and the mixing coefficients it uses are its own arrays,
read through `verticalFlux()`, `eddyViscosity()` and `eddyDiffusivity()`.

## 1.3 Mode splitting

The surface gravity wave travels at \f$\sqrt{gH}\f$, 22 m/s in 50 m of water, where \f$g\f$ is the
gravitational acceleration (9.80665 m/s²). An explicit scheme that resolved it in three dimensions
would need a time step of about a second for every cell. The internal (baroclinic) wave and the
advective velocities that matter for stratification are two to three orders of magnitude slower.
FVQual therefore splits the work:

- The **external (barotropic) mode** (@ref fvq_hydro_ref_ch4_barotropic "Chapter 4") solves the
  depth-averaged shallow-water equations on the horizontal mesh with an explicit Godunov scheme. It
  takes as many substeps as its own Courant condition requires inside each internal step, and it
  accumulates the water volume that crosses every edge.
- The **internal (baroclinic) mode** (@ref fvq_hydro_ref_ch5_internal_mode "Chapter 5") advances the
  three-dimensional velocity, the layer geometry and the transported scalars once per internal step,
  at the advective and internal-wave limit.

Splitting creates a consistency problem: the depth integral of the three-dimensional transport need
not equal what the external mode moved. FVQual removes the disagreement in two places. After the
internal momentum update, the thickness-weighted depth mean of the three-dimensional velocity is
replaced by the external-mode velocity (the **mode adjustment**). The layer fluxes through each edge
are then corrected so that their sum equals the edge volume the external mode accumulated over the
step, divided by the step (the **flux reconciliation**). With both, the vertical flux diagnosed from
continuity vanishes at the free surface to round-off, and a uniform tracer stays uniform. The
maximum residual is reported as `InternalModeDiagnostics::surfaceFluxResidual`.

## 1.4 Order of operations in one internal step {#fvq_hydro_ch1_step_order}

`InternalModeSolver::step(dt)` performs the following, in this order. Every later stage reads the
results of the earlier ones.

1. **Guards.** \f$\Delta t\f$ must be positive and finite ("internal time step must be positive").
   An active scalar or reactive derivative trace must still match the state; a reaction network with
   rate laws must have been compiled.
2. **Scheduled controls.** If a scheduled operation change (Chapter 11) falls strictly inside
   \f$(t, t + \Delta t)\f$, the step is handed to `advance(dt)`, which ends substeps at the change
   times. Otherwise the controls in force at \f$t\f$ are applied: source discharges and inflow
   values, structure openings, tailwater and demands, outlet-group demands and targets, transfer
   rates, boundary discharges, stages and values, and the meteorology record.
3. **Density** from the current temperature (and salinity, if configured) by the equation of state
   (@ref fvq_hydro_ref_ch6_equation_of_state "Chapter 6").
4. **Operations** (@ref fvq_hydro_ref_ch10_structures "Chapter 10"): internal transfers write their
   rates into their paired sources; outlet groups split their demand into port schedules (only when
   the model carries temperature); structures are rated at the external-mode surface; every source
   is placed over the cells of its column against the current density field; the column totals go
   to the external mode as volumetric sources.
5. **Gross withdrawal limit.** If \f$\Delta t\f$ exceeds the cell-depletion limit of the placed
   withdrawals (Chapter 10), the step is handed to `advance(dt)`.
6. **Rollback point.** If the model has structures or open boundaries, whose actual discharge is
   known only after the external subcycle, a complete checkpoint of the solver is taken (§1.7).
7. **Wind stress** per column: from `InternalModeOptions::windStressX/Y` when meteorology is off,
   from the quadratic drag law when it is on (@ref fvq_hydro_ref_ch11_boundaries "Chapter 11").
8. **Density and vertical mixing** coefficients at every interior interface: Richardson damping by
   default, or the optional \f$k\f$–\f$\varepsilon\f$ closure
   (@ref fvq_hydro_ref_ch7_vertical_mixing "Chapter 7").
9. **Baroclinic pressure gradient** in every cell from the density anomaly
   (@ref fvq_hydro_ref_ch5_internal_mode "Chapter 5"), on the geometry the step begins with.
10. **Old cell volumes** are saved for transport and for the vertical-flux diagnosis. The process
    budget starts on the first step.
11. **Coupling forces for the external mode.** The thickness-weighted column mean of the baroclinic
    acceleration becomes the external mode's depth-distributed body acceleration; the wind stress
    becomes its surface stress. Both are held fixed for the step.
12. **External subcycle.** The edge-volume accumulators are cleared and the external mode advances
    exactly \f$\Delta t\f$ in substeps at its own Courant limit. Before each substep, head-rated
    structures are re-rated against the evolving surface and the column source totals are
    refreshed; the volume each structure releases is accumulated.
13. **Restated sources.** Each structure's source is set to its mean release over the step
    (accumulated volume divided by \f$\Delta t\f$); each open boundary's source is set to the volume
    its edges passed. If either exists, the sources are placed again against the current density.
14. **Retry.** If the actual gross withdrawal now exceeds the depletion limit for \f$\Delta t\f$ and
    a rollback point exists, the solver is restored and the interval is re-run by `advance(dt)` with
    the maximum internal step temporarily capped at the limit.
15. **Internal momentum** on the old geometry: explicit horizontal and vertical advection (with the
    previous step's layer fluxes), horizontal viscosity, baroclinic acceleration and Coriolis, then an
    implicit vertical viscosity solve per column with surface wind stress and bed drag.
16. **New layer geometry** from the new external free surface (Chapter 9).
17. **Mode adjustment**: the depth mean of the three-dimensional velocity is replaced by the external
    velocity; \f$\eta\f$, \f$\bar u\f$ and \f$\bar v\f$ are copied into the state store.
18. **Layer fluxes** through every interior edge from the adjusted velocities and the new geometry,
    corrected to the external transport; **vertical fluxes** from continuity, integrated up from
    the bed; the surface residual is recorded and set to zero.
19. **Water budget**: every source's volume is booked by its origin.
20. **Scalar transport** of every transported species on the reconciled fluxes (advection,
    horizontal diffusion, implicit vertical diffusion), then the surface heat flux. These belong to
    the @ref fvq_quality_reference_manual "Water Quality Reference Manual"; Chapter 8 of this volume
    covers horizontal diffusion and Chapter 7 the vertical diffusion matrix.
21. **Settling**, then **reactions** (Water Quality Reference Manual).
22. **Density** from the transported and reacted temperature, so the next step's pressure gradient
    reflects it.
23. The clock advances by \f$\Delta t\f$; the diagnostics record the step, the total volume and the
    largest horizontal speed.

The step order uses density at two different times. Mixing (stage 8) and the pressure gradient
(stage 9) see the density at the start of the step. Source placement (stages 4 and 13) sees the
same density. Reactions that change temperature affect the density of the *next* step.

## 1.5 Advancing an interval

`InternalModeSolver::advance(duration)` sets a target time \f$t + \mathrm{duration}\f$ and repeats

\f[
\Delta t = \min\left( \Delta t_{\mathrm{stable}},\; t_{\mathrm{target}} - t,\; t_{\mathrm{next\ control}} - t \right)
\f]

followed by `step(dt)`, while \f$t\f$ is more than \f$10^{-12}\f$ s short of the target. It then
sets the clock to the target exactly. \f$\Delta t_{\mathrm{stable}}\f$ is `stableTimeStep()`
(§1.6). The external mode inside each step lands on its own target in the same way, by trimming
its last substep, so the two clocks agree to the bit.

A **coupling interval** is what the component advances per `update()` call:

- With no inflow series, `FVQualComponent::update` advances the smaller of `coupling_interval_s`
  and the time remaining to `duration_s`, by `advance`.
- With a recorded inflow file, it advances the next recorded frame through
  `Coupling::IntervalTransferReceiver::apply`, which adds the frame's inflows as temporary sources
  for exactly the frame interval, takes a checkpoint, advances, and restores the checkpoint and
  refuses the frame if the advance fails (Chapter 10, §1.7).
- With a live integrated inflow input, it applies the donor's interval in the same way.

Before advancing, the component applies the wired air-temperature input or the
`met_air_temperature` series (interpolated at the model day) to the meteorology. After advancing it
publishes the layered outputs. The order of exchange between components is set by the composition
workflow, not by FVQual; see @ref fvq_engine_ch1_conceptual_model "Engine Manual Chapter 1".

## 1.6 Time-step control

The internal step is the smallest of four limits, each scaled by the internal Courant number
\f$C_r\f$ (`InternalModeOptions::cflNumber`, default 0.5):

| Limit | Expression | Chapter |
|---|---|---|
| Horizontal advection and internal wave | \f$C_r\, d_{\min} / \max\left( \max_{\mathrm{cells}} \Vert \mathbf{u} \Vert,\ \sqrt{g' H_{\max}} \right)\f$ | 5 |
| Vertical advection | \f$C_r \min_{\mathrm{cells}} \Delta z / \vert \omega \vert_{\mathrm{true}}\f$, with \f$\omega\f$ converted to interface area | 5 |
| Floor and ceiling | clamp to \f$[\Delta t_{\min}, \Delta t_{\max}]\f$ = [0.001, 300] s by default | 5 |
| Gross withdrawal | \f$C_r \min_{\mathrm{cells}} V / Q_{\mathrm{out}}\f$, never raised to the floor | 10 |

Here \f$d_{\min}\f$ is the smallest centroid distance across an interior edge (m),
\f$g' = g (\rho_{\max} - \rho_{\min})/\rho_0\f$ is the reduced gravity of the domain-wide density
contrast (m/s²), \f$H_{\max}\f$ is the deepest column (m), \f$\rho_0\f$ is the Boussinesq reference
density (1000 kg/m³), and \f$Q_{\mathrm{out}}\f$ is the gross placed withdrawal from a cell (m³/s).

The external mode has its own limit, \f$C_r^{e} \min_i A_i / \sum_e L_e (\vert u_n \vert + \sqrt{gH_i})\f$
with \f$C_r^{e} = 0.45\f$, clamped to [10⁻⁶, 60] s (Chapter 4). It is not part of the internal
limit: the external mode subcycles inside whatever internal step is chosen. The internal floor of
0.001 s can exceed the advective limit. Both modes count the steps raised to their floor
(`clampedSteps`, Chapters 4 and 5); the C API's `FVQ_Diagnostics` does not carry the counts.

The only composition key in this group is `maximum_time_step_s` (the internal ceiling,
default 300 s). The others are `FVQ_Options` fields of the C API (`cflNumber`, `minTimeStep`,
`maxTimeStep`) and the native `InternalModeOptions`; see
@ref fvq_engine_ch5_api "Engine Manual Chapter 5".

## 1.7 Checkpoints and rollback of the hydrodynamic state {#fvq_hydro_ch1_checkpoints}

`InternalModeSolver::checkpoint(message)` returns an opaque token holding a complete copy of the
solver: the layered mesh (interface elevations, thicknesses, volumes, interface areas, storage
curves), the state store (\f$\eta\f$, \f$\bar u\f$, \f$\bar v\f$, \f$u\f$, \f$v\f$, \f$\rho\f$
and every species), the external solver (conserved state, sources, boundaries, accumulators,
storage curves), the turbulence state, the sources, structures, outlet groups and transfers with
their recorded discharges, the meteorology, the operation schedules, the process budget and audits,
the diagnostics, the private working arrays that carry history (previous layer fluxes and vertical
fluxes, mixing coefficients, old volumes), and a clone of the pressure closure. Scratch arrays that
each diffusion substep overwrites entirely are re-allocated instead of copied.

`restoreCheckpoint(token, message)` accepts a token only if it was made by the same solver object
since its last `initialize()` or `reset()`; each of those increments a generation counter that
invalidates older tokens ("checkpoint belongs to another solver configuration"). It checks that every
state array has its original size, copies the saved values **into the existing state arrays** — so
pointers held by the C API and by output views stay valid — replaces the mesh, advances the mesh's
geometry epoch so views know the geometry changed, and replaces the solver's private state. A
pressure closure that cannot clone itself makes `checkpoint` fail ("pressure closure does not
support checkpoint replay"). The external solver's per-substep source updater captures the owning
solver, which is the other reason a token cannot be restored into another solver.

Three callers use this:

| Caller | When | Effect |
|---|---|---|
| `InternalModeSolver::step` | structures or open boundaries present (§1.4 stage 6) | restores and re-runs a step whose actual withdrawal exceeded the depletion limit |
| `IntervalTransferReceiver::apply` | every recorded or live inflow interval | restores the solver and removes the frame's ledger entries when the advance fails; the error text ends "; interval rolled back" |
| `FVQualComponent::saveState` / `restoreState` | on request, in `Updated` or `Done` status | issues tokens `fvqual-memory-v1:<n>` that also hold the interval receiver, the next recorded frame, the last accepted transfer and the air-temperature input |

Tokens are in-memory replay and rollback points for the same simulation. They are not a restart
file: nothing is written to disk, and a token is meaningless to another process or another
solver. Each token costs a full copy of the mesh, the state and the solver.

Restoring and re-running reproduces the original trajectory bitwise:
`CompletionReplay.RestoresHistorySourcesAndStableStateViewsExactly` advances 0.1 s, restores,
advances again and requires the species, \f$\eta\f$ and \f$u\f$ arrays to be identical, the
species array pointer to be unchanged and the geometry epoch to have advanced; a token from another
solver is refused. `CompletionCoupling.NumericalFailureRollsBackPartialAdvanceAndClosureHistory`
injects a pressure-closure failure on the second call inside an interval and requires the clock,
species and \f$\eta\f$ to return to their initial values, no receipt to be kept, and the closure's
own call counter to be restored. `MomentumGeometry.TaperedViscosityMatchesIndependentTwoBoxImpulse`
requires the momentum audit to be restored and a replayed step to reproduce the dissipation bitwise.
`GrossTurnover.ActualBoundaryWithdrawalRetriesWithoutCountingRejectedWater` exercises the
step-level retry and requires the budget not to count water from the rejected attempt.

## 1.8 Inputs that reach the hydrodynamics {#fvq_hydro_ch1_inputs}

Most hydrodynamic coefficients have compiled defaults. A composition run reaches only a few of them;
the C API and Python reach more; the remainder are native C++ settings. The table lists every
coefficient named in this volume. Composition keys are documented in
@ref fvq_engine_ch2_arguments "Engine Manual §2.2" (arguments) and
@ref fvq_engine_ch2_operations "§2.5" (operations); C API fields in
@ref fvq_engine_ch5_api "Chapter 5".

| Coefficient | Symbol | Default | Composition | C API / Python | Native only |
|---|---|---|---|---|---|
| Gravitational acceleration | \f$g\f$ | 9.80665 m/s² | — | `gravity` | |
| Boussinesq reference density | \f$\rho_0\f$ | 1000 kg/m³ | — | `referenceDensity` | |
| Coriolis parameter | \f$f\f$ | 0 1/s | — | `coriolis` | |
| Neutral eddy viscosity | \f$\nu_0\f$ | 10⁻² m²/s | — | `neutralViscosity` | |
| Background viscosity | \f$\nu_b\f$ | 10⁻⁶ m²/s | — | `backgroundViscosity` | |
| Background diffusivity | \f$K_b\f$ | 10⁻⁷ m²/s | — | `backgroundDiffusivity` | |
| Convective mixing | \f$K_c\f$ | 0.1 m²/s | — | `convectiveMixing` | |
| Stable-mixing multipliers | \f$s_\nu, s_K\f$ | 1, 1 | — | — | `stableViscosityScale`, `stableDiffusivityScale` |
| Two-equation closure switch | — | off | — | — | `useTurbulenceClosure` |
| Horizontal viscosity | \f$\nu_h\f$ | 0 | — | `horizontalViscosity` | |
| Horizontal diffusivity | \f$K_h\f$ | 0 | `horizontal_diffusivity_m2_s` | `horizontalDiffusivity` | |
| Bed roughness (Manning) | \f$n_M\f$ | 0.03 s/m^(1/3) | mesh package `roughness` per face | `manningN` | `setManning` |
| Uniform wind stress | \f$\tau_x, \tau_y\f$ | 0 Pa | meteorology section (replaces it) | `windStressX/Y` | |
| Wind drag coefficient, air density | \f$C_D, \rho_a\f$ | 1.3×10⁻³, 1.225 kg/m³ | `drag_coefficient`, `air_density_kg_m3` | — | |
| Internal Courant number | \f$C_r\f$ | 0.5 | — | `cflNumber` | |
| Internal step floor and ceiling | \f$\Delta t_{\min}, \Delta t_{\max}\f$ | 0.001 s, 300 s | `maximum_time_step_s` (ceiling) | `minTimeStep`, `maxTimeStep` | |
| Salinity species for the equation of state | — | none (fresh water) | — | — | `salinitySpeciesId` |
| External Courant number, dry depth, step bounds | \f$C_r^{e}, h_{\mathrm{dry}}\f$ | 0.45, 10⁻³ m, [10⁻⁶, 60] s | — | — | `BarotropicOptions` (standalone external solver only) |
| Pressure-closure density reconstruction | — | piecewise linear | — | — | `HydrostaticPressureClosure::Options` |
| \f$k\f$–\f$\varepsilon\f$ coefficients | Table 7-2 | standard set | — | — | not reachable through `InternalModeSolver` |
| Layer count, sigma interfaces | \f$K\f$, \f$s_k\f$ | 10, uniform | `layer_count`, `sigma_interfaces` | `FVQ_SigmaSpec` | |
| Sigma stretching | \f$\theta, b_\sigma\f$ | uniform | — (`fvqual mesh --theta` for inspection) | `FVQ_SigmaSpec` | |
| Minimum layer thickness | \f$\Delta z_{\min}\f$ | 0.05 m | — | `FVQ_SigmaSpec` | |

The internal solver passes \f$g\f$, \f$\rho_0\f$ (as the external water density), \f$n_M\f$ and
the uniform wind stress to the external solver; the external Courant number, dry depth and step
bounds keep their `BarotropicOptions` defaults under the internal mode. Hydraulic structures rate
with the configured gravity as well (Chapter 10).

## 1.9 What is not represented

- **Non-hydrostatic pressure.** Vertical accelerations are neglected (Chapter 5). The pressure
  closure is an interface so a non-hydrostatic correction can be added, but none exists.
- **Three-dimensional wetting and drying.** Every column must be wet when the internal mode starts,
  and a column whose surface reaches its bed stops the run (Chapter 9). The external solver alone
  handles wet and dry cells.
- **Rotation of the depth-mean flow.** The Coriolis term appears only in the three-dimensional
  momentum; the external mode has none, so the depth-averaged velocity feels no rotation
  (Chapters 5 and 11).
- **Sub-grid momentum for storage curves.** A storage curve corrects continuity and the friction
  depth, not the momentum flux or the bank pressure (Chapter 9).
- **Salinity in compositions.** The equation of state supports salinity, but a composition has no key
  that names a salinity species, so composition runs use fresh water (Chapter 6).
- **Initial depth-mean velocity.** The external mode always starts at rest, so the first mode
  adjustment discards the depth mean of `initial_velocity_x_m_s` and `initial_velocity_y_m_s`; only
  their departure from the depth mean survives (Chapter 5).

## 1.10 Verification overview

The hydrodynamics is tested by unit tests in `tests/` (run by ctest), by the animated analytical
benchmarks in `verification/scenarios.cpp` (`fvqual-verify`), and by the DeGray Lake seasonal
comparison (@ref fvq_application_ch4_degray). Each chapter lists its tests; the main groups are:

| Property | Tests | Chapter |
|---|---|---|
| Lake at rest, mass closure, seiche period, wind setup, Ritter dam break, CFL | `test_barotropic.cpp` | 4 |
| Friction and bed slope together under flow | `test_macdonald.cpp` | 4 |
| Characteristic open boundaries | `test_openboundaries.cpp`, `test_boundarytransport.cpp` | 11 |
| Pressure gradient, rest states, mode consistency, internal seiche, lock exchange | `test_internalmode.cpp` | 5 |
| Vertical exchange geometry, wind and bed stress in tapers | `test_momentumgeometry.cpp` | 7 |
| Density | `test_equationofstate.cpp` | 6 |
| \f$k\f$–\f$\varepsilon\f$ closure | `test_turbulence.cpp` | 7 |
| Storage curves, conveyance depth | `test_hypsography.cpp`, `test_conveyance.cpp` | 9 |
| Mesh build and qualification | `test_horizontalmesh.cpp`, `test_layeredmesh.cpp`, `test_meshqualification.cpp`, `test_sigmaspec.cpp` | 2, 3 |
| Sources, withdrawal, structures, groups, transfers, turnover | `test_sources.cpp`, `test_structures.cpp`, `test_outletgroups.cpp`, `test_transfers.cpp`, `test_grossturnover.cpp` | 10 |
| Checkpoint and rollback | `test_completion.cpp` and others named in §1.7 | 1 |

## 1.11 Source map

| Step | File | Function |
|---|---|---|
| Step order, budgets, controls | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::step`, `applyOperationControls`, `nextOperationTime` |
| Interval advance | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::advance` |
| Internal time step | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::stableTimeStep` |
| Checkpoint and restore | [internalcheckpoint.cpp](../../../../../src/hydro/internalcheckpoint.cpp) | `InternalModeSolver::checkpoint`, `restoreCheckpoint`, `reset` |
| Coupling interval | [fvqualcomponent.cpp](../../../../../src/component/fvqualcomponent.cpp) | `FVQualComponent::update`, `saveState`, `restoreState` |
| Interval inflow frames | [intervaltransfer.cpp](../../../../../src/coupling/intervaltransfer.cpp) | `IntervalTransferReceiver::apply` |
| Options | [internalmode.h](../../../../../include/fvqual/hydro/internalmode.h) | @ref FVQual::Hydro::InternalModeOptions |
