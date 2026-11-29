@page fvq_hydro_ref_ch11_boundaries Chapter 11: Open Boundaries and External Forcing

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

This chapter documents what forces the water from outside the model: open boundaries, which let water
cross the edge of the mesh with the information the characteristics allow; the wind stress at the
surface; the Coriolis term; and the operation schedules that change sources, structures, boundaries
and weather during a run. The input syntax of `open_boundaries` and `meteorology` is in
@ref fvq_engine_ch2_forcing "Engine Manual §2.4"; the heat the meteorology carries is in the
@ref fvq_quality_reference_manual "Water Quality Reference Manual".

## 11.1 Scope

An open boundary is a set of exterior edges with one boundary type. In the external mode it supplies
the ghost state of an HLLC flux (Chapter 4), so the depth-averaged water and momentum that cross it
are computed by the same Riemann solver as interior edges. In the internal mode the water that crossed
becomes a placed source in the adjacent column, with a composition, so three-dimensional transport
sees it with the same placement and conservation rules as a tributary (Chapter 10). Every edge without
an open boundary is a reflective wall.

## 11.2 What a boundary may impose

In the outward-normal direction the shallow-water equations carry information at the speeds
\f$u_n \pm c\f$, with \f$u_n\f$ the outward normal velocity and \f$c = \sqrt{gH}\f$ (m/s). When the
flow is subcritical (\f$\vert u_n \vert < c\f$) one characteristic leaves and one enters, so exactly
one condition may be imposed from outside; the other is supplied by the **outgoing Riemann invariant**
evaluated inside,

| | | | |
|---|---|---|---|
| \f[R = u_{n,L} + 2\sqrt{g H_L}\f] | Outgoing invariant of the interior state \f$L\f$ (m/s) | (11-1) | |

Imposing two conditions over-determines the problem and the surplus reflects into the domain as
spurious waves; imposing none under-determines it. A supercritical outflow takes no condition, because
nothing outside can reach in; a supercritical inflow needs two.

## 11.3 Ghost states {#fvq_hydro_ch11_ghost}

`BarotropicSolver::ghostState` builds the exterior state \f$(H_g, u_{n,g}, u_{t,g})\f$ of a boundary
edge from the interior state \f$(H_L, u_{n,L}, u_{t,L})\f$ and bed \f$b_L\f$. The tangential velocity
is always copied, \f$u_{t,g} = u_{t,L}\f$, and the ghost bed is the interior bed.

| Type (`type`) | Ghost state | Imposes |
|---|---|---|
| Wall (`wall`) | \f$H_g = H_L\f$, \f$u_{n,g} = -u_{n,L}\f$ | no normal flow |
| Transmissive (`transmissive`) | \f$H_g = H_L\f$, \f$u_{n,g} = u_{n,L}\f$ | nothing (zero gradient) |
| Stage (`stage`) | supercritical outflow (\f$u_{n,L} \ge c_L\f$): \f$H_g = H_L\f$, \f$u_{n,g} = u_{n,L}\f$. Otherwise \f$H_b = \eta_b - b_L\f$; if \f$H_b \le h_{\mathrm{dry}}\f$ a wall; else \f$H_g = H_b\f$, \f$u_{n,g} = R - 2\sqrt{g H_b}\f$ | water-surface elevation \f$\eta_b\f$ (`stage_m`) |
| Inflow (`inflow`) | \f$q \le 0\f$: a wall. With a supercritical depth \f$d > 0\f$: \f$H_g = d\f$, \f$u_{n,g} = -q/d\f$. Otherwise \f$H_g\f$ solves (11-2) and \f$u_{n,g} = -q/H_g\f$ | inflow per unit edge length \f$q\f$ (`specific_discharge_m2_s`, positive into the domain); for a supercritical inflow also the depth (`supercritical_depth_m`) |

For a subcritical inflow the depth is the one that makes the imposed discharge consistent with the
invariant the interior sends out:

| | | | |
|---|---|---|---|
| \f[-\frac{q}{H} + 2\sqrt{gH} = R\f] | Inflow depth | (11-2) | |

The left side increases monotonically from \f$-\infty\f$ to \f$+\infty\f$ in \f$H\f$, so the root is unique.
It is found by bisection: the lower bound is \f$10^{-6}\f$ m; the upper bound starts at
\f$\max(H_L, 1)\f$ m and doubles while the residual is negative and the bound is below \f$10^6\f$ m;
then 60 halvings. Bisection cannot fail near \f$H \to 0\f$, where Newton's method could. The root is
used whether or not the resulting state is subcritical; give `supercritical_depth_m` for an inflow
that really is supercritical.

A stage boundary pins \f$\eta\f$, which reflects an incident wave with inverted phase much as a wall
reflects it unchanged: non-reflection is a property of the transmissive type, not of a well-posed
stage. `OpenBoundaries.ATransmissiveBoundaryLetsAWaveLeaveInsteadOfBouncing` measures less than 20%
of the wall's residual disturbance energy with a transmissive end and more than 50% with a stage end.
A sudden stage drop drives a rarefaction whose boundary discharge is known exactly,
\f$u_b = 2(\sqrt{g h_0} - \sqrt{g h_b})\f$, \f$q = h_b u_b\f$; the characteristic treatment reaches
98.7% of it, where copying the interior velocity reaches 96.5%
(`OpenBoundaries.ASuddenStageDropDrivesTheExactRarefactionDischarge`, 2% tolerance).

**Accounting.** Each boundary's volume rate on the last external substep is
`boundaryFlux(index)` (m³/s, positive into the domain); the volume over an internal step comes from
the accumulated edge volumes (4-17). Per-boundary discharges and stages can be changed during a run
(`setBoundaryDischarge`, refused when negative; `setBoundaryStage`), which is how schedules apply.

**Configuration.** Each boundary lists its exterior edges by zero-based node pairs (`node_pairs`).
Messages: "unknown boundary type"; "boundary needs zero-based endpoint node pairs"; "boundary node pair
needs two integer indices"; "boundary pair is not an exterior reservoir edge"; "boundary edge assigned
more than once"; "boundary depth must be nonnegative"; "an inflow's specific discharge is positive into
the domain; use a Stage or Transmissive boundary to let water leave"; "boundary 'id' has no edges";
"edge e already carries a boundary condition"; "boundary temperature requires temperature".

## 11.4 Open boundaries in the three-dimensional transport {#fvq_hydro_ch11_binding}

`InternalModeSolver::bindOpenBoundaries(placement)` (called once by the operations configuration)
creates one source per (boundary, adjacent column) pair, of origin *boundary*, marked externally
accounted so it never enters the column totals the external mode receives ("open boundaries are
already bound"; "no open boundaries have been added to the external mode"). After every external
subcycle (§1.4 stage 13), `refreshBoundarySources(dt)` sets each pair's source from the water its edges
passed:

| | | | |
|---|---|---|---|
| \f[V_b = -\sum_{e \in b} \mathcal{V}^{\mathrm{acc}}_e, \qquad Q_b = \frac{V_b}{\Delta t}\f] | Volume into the column over the step, and the source rate | (11-3) | |

The placement follows the sign. **Arriving water** uses the configured placement: density-matched
through the operations configuration (a tributary entering a stratified reservoir sinks to its own
density), selectable through the native API. **Leaving water** is withdrawn uniformly over the column:
a boundary has no outlet elevation or width, so it gets no selective-withdrawal envelope (the source
records that a density-based placement of outflow left a mode-consistency residual of
\f$1.2\times10^{-2}\f$ where uniform placement gives \f$10^{-15}\f$). Model an opening whose withdrawal
depth matters as a structure.

**Composition.** Leaving water carries the ambient values. Arriving water carries, per species, either
a prescribed value (`temperature_c`, `concentrations`, or their schedule; `setBoundaryValue`) or, when
none is set, the **ambient** value: the placement-weighted mean of the cells it is placed into,
computed at transport time after the placement, so an unconfigured boundary is transparent to
constituents rather than a source of distilled water. The column mean would be the wrong ambient: an
inflow placed by density into the hypolimnion and given the whole column's average would import
epilimnion water to the bed.

**Placement temperature.** Placement (stage 13) precedes transport (stage 20), where the composition
is set, so the placement gives arriving water its temperature first: the prescribed `temperature_c`
when one is set, and otherwise the receiving column's volume-mean temperature
\f$\bar T_i = \sum_k V_{i,k} T_{i,k} / \sum_k V_{i,k}\f$. The column mean is used for placement only;
the composition stays the placement-weighted ambient value above, so an ambient boundary remains
transparent. Before, placement used the temperature the previous step's transport had set, the 10 °C
source default on the first step, and an ambient inflow stayed at the level of 10 °C water for good: at
the bed of a reservoir warmer than that throughout.

The three-dimensional layer fluxes through boundary edges are zero, so the momentum a boundary brings
reaches the internal velocity only through the mode adjustment. The vertical flux (5-16) includes the
boundary sources, so the mode-consistency residual stays at round-off with a boundary open.

Horizontal diffusion has no flux through open boundaries (Chapter 8). The scalar and reactive
derivative traces refuse open boundaries.

## 11.5 Wind stress {#fvq_hydro_ch11_wind}

At stage 7 of every step (§1.4) the solver fills one surface stress per column. With meteorology off
it is the uniform `InternalModeOptions::windStressX/Y` (Pa; C API fields; zero in a composition).
With meteorology on it is the quadratic drag law of the weather in force for that column:

| | | | |
|---|---|---|---|
| \f[\vec{\tau}_s = \rho_a\, C_D\, U_w^2 \left( \cos\theta,\ \sin\theta \right)\f] | Surface wind stress (Pa) | (11-4) | |

\f$U_w\f$ is the wind speed (m/s, `wind_speed_m_s`, non-negative), \f$\theta\f$ the direction the wind
blows **towards** (radians, zero along \f$+x\f$, counter-clockwise; `wind_towards_rad`), \f$\rho_a\f$
the air density (`air_density_kg_m3`, 1.225 kg/m³) and \f$C_D\f$ the drag coefficient
(`drag_coefficient`, \f$1.3\times10^{-3}\f$). Meteorological records and CE-QUAL-W2's `PHI` give the
direction the wind comes **from**; convert at the input (add \f$\pi\f$ and rotate to the mesh's
\f$x\f$ axis). \f$C_D\f$ is site dependent: sheltered reservoirs are often calibrated below the
open-water value. The stress uses the stored wind speed directly; the wind and evaporation heights
(`wind_height_m`, `evaporation_height_m`) convert the wind only for the heat budget's wind function.
Wind and direction may be uniform or one value per column. The same per-column stress drives

- the external mode, as a surface stress (4-12), not as a body force;
- the internal mode, through the surface row of the vertical momentum solve (5-10);
- the \f$k\f$–\f$\varepsilon\f$ closure, through the surface friction velocity (7-11).

All three read the stress computed for the step; the source records that a force lagged across a
subcycling interval once turned millimetres of surface tilt into metres.

**Meteorology defaults.** Meteorology is switched on by an operations `meteorology` section or by the
`met_air_temperature` series argument. The series sets only the air temperature; every other weather
variable keeps its default, including a wind of **2 m/s blowing toward \f$+x\f$**, which gives
\f$\tau_x = 1.225 \times 1.3\times10^{-3} \times 2^2 = 6.4\times10^{-3}\f$ Pa. A closed 400 m, 5 m deep
basin given only an air-temperature series develops a steady setup of \f$3.9\times10^{-5}\f$ m across
it and a wind-driven circulation that the same basin without the series does not have. Set
`wind_speed_m_s` explicitly when the wind matters, including to zero.

## 11.6 Coriolis {#fvq_hydro_ch11_coriolis}

The Coriolis parameter \f$f\f$ (1/s; `InternalModeOptions::coriolis` and `FVQ_Options::coriolis`;
default 0; the composition key `coriolis_parameter_s_inv`) enters the internal momentum predictor (5-9) and the external
forcing (4-14): \f$\partial u/\partial t \mathrel{+}= f v\f$, \f$\partial v/\partial t \mathrel{-}= f u\f$,
both by the trapezoidal rule. Set
\f$f = 2\Omega\sin\phi\f$ with \f$\Omega = 7.2921\times10^{-5}\f$ rad/s and \f$\phi\f$ the latitude:
\f$1.03\times10^{-4}\f$ s⁻¹ at 45° N, negative in the southern hemisphere. Rotation matters when the
basin is wider than the internal Rossby radius \f$c_i / f\f$, with \f$c_i\f$ the internal wave speed:
for \f$c_i = 0.3\f$ m/s at 45° that is about 3 km. Both the depth mean and the shear rotate, and
the trapezoidal rule keeps an inertial oscillation's amplitude where forward Euler would grow it by
\f$\sqrt{1 + (f\Delta t)^2}\f$ per step (1.00045 at \f$f\Delta t = 0.03\f$). Its phase error is about
\f$(f\Delta t)^3/12\f$ rad per step.

## 11.7 Operation schedules {#fvq_hydro_ch11_schedules}

Operations can change during a run through `schedule` records (sources, structures, outlet groups,
transfers, open boundaries) and `records` (meteorology). Each record has `time_s`, the elapsed model
time in seconds from the start of the run; the first record must be at 0 and the times must increase
strictly. The configuration turns them into `OperationControl`s, which the solver applies as
**piecewise-constant** values:

- At the start of every step the value of each control is that of its last record with
  \f$t_r \le t + 10^{-12}\f$ s.
- `advance` ends each step at the next record time, and a `step` that would straddle one is subdivided,
  so a change always takes effect at a step boundary exactly at its time, never interpolated.

| Section | Schedulable fields | Applied through |
|---|---|---|
| `sources` | `discharge_m3_s`, `temperature_c`, `concentrations` | `SourceSet::setDischarge`, `setInflowValue` |
| `structures` | `opening`, `tailwater_elevation_m`, `scheduled_discharge_m3_s` | `StructureSet::setOpening`, `setTailwater`, `setSchedule` |
| `outlet_groups` | `demand_m3_s`, `target_temperature_c` | `OutletGroupSet::setDemand`, `setTarget` |
| `internal_transfers` | `discharge_m3_s` | `TransferSet::setDischarge` |
| `open_boundaries` | `specific_discharge_m2_s`, `stage_m`, `temperature_c`, `concentrations` | `setBoundaryDischarge`, `setBoundaryStage`, `setBoundaryValue` |
| `meteorology` | whole weather records: `air_temperature_c`, `dew_point_c`, `wind_speed_m_s`, `wind_towards_rad`, `cloud_fraction`, `shortwave_w_m2`, `pressure_pa`, `albedo` | replaces the meteorology field |

A meteorology record changes only the fields it names; the others keep the values of the previous
record (the first record starts from `values`). Messages: "schedule must have records starting at
time_s = 0"; "schedule times must increase from zero in elapsed seconds"; "weather records must
increase from time_s = 0"; "unsupported scheduled control: name"; "scheduled values must be finite
numbers"; "opening must be in [0,1]"; "scheduled magnitude/concentration must be nonnegative".

## 11.8 Example: wind setup in a closed basin {#fvq_hydro_ch11_example}

The example `hydro-wind-setup` runs a rectangular basin 400 m long, 50 m wide and 5 m deep, four
columns of 100 m and three layers, at 10 °C, under a steady 5 m/s wind toward \f$+x\f$, for one hour
with ten-minute coupling intervals:

@verbinclude hydro-wind-setup/case.json

By (11-4) the stress is \f$\tau_x = 1.225 \times 1.3\times10^{-3} \times 5^2 = 0.0398\f$ Pa. A closed
basin at steady state has no net transport, so the wind stress is balanced by the surface slope,
\f$d\eta/dx = \tau_x/(\rho_0 g H)\f$, and between the first and last column centroids
(\f$\Delta x = 300\f$ m) the setup is

\f[
\Delta\eta = \frac{0.0398125 \times 300}{1000 \times 9.80665 \times 5} = 2.4358\times10^{-4}\ \mathrm{m}.
\f]

The run reports `completed 6 steps; manifest at ./output/run.json`, and its `output/fields.csv` holds
the column surfaces at the end of the hour:

```text
3600,eta,0,-0.00012182002712002316
3600,eta,1,-4.0607852043628156e-05
3600,eta,2,4.0609165974814232e-05
3600,eta,3,0.00012181871319238979
```

The computed setup, 0.00012181871 + 0.00012182003 = \f$2.4364\times10^{-4}\f$ m, is within 0.03% of the
balance, and the surface is linear across the basin. It is already steady at the first report (600 s).
The velocity of the three layers is the wind-driven circulation, downwind at the surface and upwind
at depth (column 0, surface to bed):

```text
3600,velocity_x,0,0.00042549001730780118
3600,velocity_x,1,-1.6854338335034209e-05
3600,velocity_x,2,-0.00023804120908261887
```

The depth mean of these velocities is not zero but \f$5.69\times10^{-5}\f$ m/s, in every column,
although no water crosses any edge at steady state. It is a property of the first-order HLL mass flux
(4-9): with \f$S_L = -c\f$, \f$S_R = c\f$ and a surface step \f$\Delta\eta\f$ between adjacent cells, the
mass flux is \f$\bar H U - (c/2)\Delta\eta\f$, so a cell velocity \f$U = c\,\Delta\eta/(2\bar H)\f$
is needed to cancel the scheme's own diffusion of the surface: here
\f$7.0024 \times 8.12\times10^{-5}/(2 \times 5) = 5.69\times10^{-5}\f$ m/s. The edge transport the internal
mode uses is the external mode's accumulated volume, which is zero, so the transport is unaffected; the
reported cell velocities carry this numerical depth-mean current wherever a steady surface slope is
held (Chapter 4, §4.12). The water budget closes to \f$6\times10^{-11}\f$ m³ (`budget_water_residual`).

## 11.9 Inputs

| Quantity | Key | Default |
|---|---|---|
| Boundary type and edges | `type`, `node_pairs` | required |
| Inflow per unit length | `specific_discharge_m2_s` | 0 m²/s |
| Stage | `stage_m` | 0 m |
| Supercritical inflow depth | `supercritical_depth_m` | 0 (subcritical) |
| Boundary inflow composition | `temperature_c`, `concentrations` | ambient |
| Wind speed and direction | `wind_speed_m_s`, `wind_towards_rad` | 2 m/s, 0 rad (when meteorology is on) |
| Drag coefficient, air density | `drag_coefficient`, `air_density_kg_m3` | \f$1.3\times10^{-3}\f$, 1.225 kg/m³ |
| Uniform stress (meteorology off) | C API `windStressX`, `windStressY` | 0 Pa |
| Coriolis parameter | C API `coriolis` | 0 1/s |

## 11.10 Assumptions and limitations

- A boundary's three-dimensional inflow is placed by a rule (density-matched or uniform), not resolved
  from a vertical profile at the boundary; outflow through a boundary is always uniform.
- The momentum a boundary brings enters the external mode only.
- No radiation condition for the three-dimensional fields; the transmissive type is zero-gradient.
- The wind stress has a constant drag coefficient; there is no wind-speed-dependent \f$C_D\f$, no
  sheltering coefficient in the core (the DeGray driver applies its own), and no atmospheric pressure
  forcing.
- Enabling meteorology through `met_air_temperature` alone imposes the default 2 m/s wind.
- The external scheme does not preserve geostrophic balance exactly (Chapter 4).

## 11.11 Verification

| Test or case | What it shows |
|---|---|
| `OpenBoundaries.MalformedBoundariesAreRefused` | Configuration refusals |
| `OpenBoundaries.AStageBoundaryDrawsTheDomainToItsLevel` | A basin above its outlet stage settles within 0.02 m of it |
| `OpenBoundaries.SteadyThroughflowCarriesTheDischargeItWasGiven` | Inflow at one end, stage at the other: entering within 2% and leaving within 5% of the imposed discharge |
| `OpenBoundaries.ATransmissiveBoundaryLetsAWaveLeaveInsteadOfBouncing` | Radiation versus reflection (§11.3) |
| `OpenBoundaries.ASuddenStageDropDrivesTheExactRarefactionDischarge` | The characteristic stage treatment against the exact rarefaction, within 2% |
| `OpenBoundaries.ASupercriticalOutflowIgnoresTheStageImposedOnIt` | A supercritical outflow does not feel the stage |
| `BoundaryTransport.ModeConsistencySurvivesAnOpenBoundary` | Residual below \f$10^{-10}\f$ m/s with a boundary open |
| `BoundaryTransport.AnAmbientBoundaryLeavesAUniformFieldAlone` | The ambient default changes the volume, not the composition |
| `BoundaryTransport.APrescribedInflowDeliversTheMassItsFluxImplies`, `BoundaryTransport.WithNoOutletTheBudgetClosesExactly` | Prescribed composition and closed budgets |
| `BoundaryTransport.ADenseInflowPlungesAndAUniformOneDoesNot` | A cold inflow placed by density sits more than 1 m deeper than a uniform one |
| `BoundaryTransport.APrescribedWarmInflowIsPlacedByItsOwnTemperatureFromTheFirstStep`, `BoundaryTransport.AnAmbientInflowIsPlacedAtItsColumnsMeanTemperature` | In a 20 to 10 °C column a 19 °C inflow settles at −3 m on the first step and an ambient one at the 15 °C mean's level, −9 m, where both used to reach the bed |
| `BoundaryTransport.MisuseIsRefused` | Binding and value refusals |
| `MeshQualification.OpenBoundaryClosesWaterAndSpeciesBudgetsAcrossCellTypes` | Budgets close through a boundary on triangle, quad and mixed meshes |
| `WindStress.*` (5 tests) | (11-4): magnitude by hand, quadratic in speed, rotation by direction, still air, one wind driving heat and momentum |
| `Barotropic.SteadyWindSetupIsHeldAgainstTheAnalyticSlope` | The setup balance of §11.8 in the external mode |
| `Barotropic.CoriolisRotatesAUniformFlowInertially`, `InternalMode.CoriolisReachesTheDepthMean`, `MomentumGeometry.CoriolisTurnsTheShearWithoutAmplifyingIt` | §11.6: inertial rotation of the depth mean and the shear without amplification |
| `verification/scenarios.cpp`: open-boundary rarefaction, radiating versus reflecting | Animated comparisons |
| `docs.example.hydro-wind-setup` | The example of §11.8 |

`OpenBoundaries.AnOpenBoundaryIsRecordedOnTheExternalSolver` checks that an added open boundary is
reported by the external solver, which is how the internal mode finds the edges to link.

## 11.12 Source map

| Step | File | Function |
|---|---|---|
| Ghost states | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::ghostState`, `addBoundary`, `setBoundaryDischarge`, `setBoundaryStage` |
| Boundary sources and composition | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::bindOpenBoundaries`, `refreshBoundarySources`, `applyBoundaryComposition`, `setBoundaryValue` |
| Wind stress | [heatbudget.cpp](../../../../../src/hydro/heatbudget.cpp), [columnphysics.h](../../../../../include/fvqual/hydro/columnphysics.h) | `windStress`, `ColumnPhysics::wind` |
| Per-column stress, Coriolis | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::step` (stage 7), `advanceMomentum` |
| Coriolis in the depth mean | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::applySourceTerms` |
| Schedules | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp), [operationsconfiguration.cpp](../../../../../src/forcing/operationsconfiguration.cpp) | `applyOperationControls`, `nextOperationTime`; `Forcing::configureOperations` |
| Meteorology fields and defaults | [forcingfield.h](../../../../../include/fvqual/forcing/forcingfield.h) | @ref FVQual::Forcing::MeteorologyField |
