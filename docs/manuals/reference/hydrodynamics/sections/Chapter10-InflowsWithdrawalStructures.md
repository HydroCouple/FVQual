@page fvq_hydro_ref_ch10_structures Chapter 10: Inflows, Selective Withdrawal and Hydraulic Structures

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

A reservoir has tributaries at its head and outlet works at its dam, and operating one means choosing
*which water* leaves. That choice is vertical. This chapter documents the physics of everything that
adds water to or removes water from a column: sources and their vertical placement, the
selective-withdrawal envelope, the gross-withdrawal time-step limit, the rating laws of weirs,
orifices, pipes and pumps, outlet groups blended to a release temperature, internal transfers between
columns, and coupled inflows. The operations input syntax (sections `sources`, `structures`,
`outlet_groups`, `internal_transfers`) is in @ref fvq_engine_ch2_operations "Engine Manual §2.5";
schedules are in @ref fvq_hydro_ref_ch11_boundaries "Chapter 11".

## 10.1 Scope

All of these act as volumetric sources on the cells of one column. A **source** has a column, a
signed discharge \f$Q\f$ (m³/s, positive adds water), a **placement** rule that gives non-negative
layer weights \f$\phi_k\f$ with \f$\sum_k \phi_k = 1\f$, and, for an inflow, a temperature and
concentrations. The cell source is \f$S_{i,k} = Q \phi_k\f$. Structures, outlet groups, transfers,
open boundaries and coupled inflows all end as sources; they differ in how \f$Q\f$ and the inflow
composition are decided. Water enters with no momentum (Chapter 4); an outflow leaves at the local
velocity and carries the ambient concentration of the cells it is drawn from.

## 10.2 Placement and mass consistency {#fvq_hydro_ch10_placement}

`SourceSet::distribute` computes each source's weights against the current geometry and density, and
fills both the per-cell sources and the per-column totals:

| | | | |
|---|---|---|---|
| \f[S_{i,k} = \sum_{s \in i} Q_s\, \phi_{s,k}, \qquad Q_i^{\mathrm{col}} = \sum_{s \in i,\ \mathrm{not\ external}} Q_s\f] | Cell sources and column totals (m³/s) | (10-1) | |

The column totals go to the external mode as its column sources \f$s_i\f$ (4-1); the cell sources go to
the vertical-flux diagnosis (5-16) and to transport. Because the totals are the sums of the same
\f$Q_s \phi_{s,k}\f$ the cells receive, the free-surface residual stays at round-off. Sources marked
*externally accounted* (open boundaries, Chapter 11) are left out of the column totals, since the
external mode already moved their water through the boundary edges; counting them again would add the
same water twice.

| Placement (key) | Weights \f$\phi_k\f$ | Reported placement elevation |
|---|---|---|
| Uniform (`uniform`) | \f$\Delta z_k / \sum_m \Delta z_m\f$ | mid-depth |
| Surface (`surface`) | 1 in layer 0 | centre of layer 0 |
| Bed (`bed`) | 1 in layer \f$K - 1\f$ | centre of the bottom layer |
| Elevation (`elevation`) | 1 in the layer whose centre is nearest `elevation_m` | that centre |
| Density-matched (`density-matched`) | 1 in the first layer, from the surface down, with \f$\rho_k \ge \rho_w(T_{\mathrm{in}})\f$; the bottom layer if none | that centre |
| Selective withdrawal (`selective-withdrawal`) | the envelope of §10.3 | the port elevation |

Uniform placement weights by thickness, not equally, so a uniform source does not concentrate in thin
layers. Density-matched placement is for inflows: a river colder than the whole reservoir reaches the
bed as an underflow, one warmer than the surface stays on top as an overflow, and one in between
interleaves at its own density. Its inflow density is \f$\rho_w(T_{\mathrm{in}})\f$ of Chapter 6, from
temperature alone; the placement puts all of the inflow in one layer and does not model entrainment
in the plunge or the near field. Selective withdrawal is for outflows. A source that contradicts its
placement is refused: "selective withdrawal describes an outflow; use "density-matched" placement
for an inflow that finds its own level", "density-matched placement describes an inflow; use
"selective-withdrawal" placement for an outflow", "a selective withdrawal cannot be given a positive discharge", "a density-matched
inflow cannot be given a negative discharge", "scheduled discharge contradicts placement".

**Composition.** For transport, each cell that inflow reaches receives the discharge-weighted mixture
of the inflows placed in it, \f$\sum_s Q_s \phi_{s,k} c_s / \sum_s Q_s \phi_{s,k}\f$ over inflows, and
each withdrawal removes \f$Q_s \phi_{s,k}\f$ at the cell's ambient value. Inflow and withdrawal loads
are booked separately, so a cell with an inflow and an equal withdrawal (zero net water) still
exchanges its inventory. The source temperature (`temperature_c`, required for an inflow) is both
the temperature the water carries and the value that sets its density for placement.

**When placement is computed.** Every step, at stage 4 of §1.4 against the density at the start of the
step, and again at stage 13 when structures or open boundaries have restated their discharges. A
plunging inflow therefore follows the thermocline as it moves, and a withdrawal envelope widens as the
stratification weakens. `placedElevation()` and `envelopeHalfHeight()` report where each source acted.

## 10.3 Selective withdrawal {#fvq_controls}

A withdrawal from stratified water draws from a horizontal band whose thickness depends on the
discharge and on the density contrast the outlet works against. FVQual implements the classic
outward layer march of Bohan and Grace (1973) and Smith et al. (1987) as restated in the CE-QUAL-W2
technical note by Zhang and Berger, at the formulation level (@ref fvq_withdrawal_sources). For a
source with discharge magnitude \f$\vert Q \vert\f$ (m³/s), port elevation \f$z_p\f$ (`elevation_m`)
and outlet width \f$W\f$ (`width_m`; zero is a point sink, positive a line sink such as a spillway
crest or a slot gate), in a column of depth \f$H\f$ and bed \f$b\f$:

**Step 1. Outlet layer** \f$o\f$: the layer whose centre is nearest \f$z_p\f$; its density is
\f$\rho_o\f$.

**Step 2. Boundary interference**: \f$c_{bi} = 2\f$ when the port lies in the bottom or top tenth of the
water column, \f$(z_p - b)/H < 0.1\f$ or \f$> 0.9\f$, where the zone can develop only on one side;
\f$c_{bi} = 1\f$ otherwise.

**Step 3. Zone limits.** March upward from \f$o - 1\f$ toward the surface. For each candidate layer \f$m\f$
at separation \f$\Delta_m = \vert z_{c,m} - z_p \vert > 0\f$ (candidates on the wrong side of the
port are skipped), with contrast \f$\delta\rho_m = \vert \rho_m - \rho_o \vert\f$:

| | | | |
|---|---|---|---|
| \f[N_m = \sqrt{\frac{g\, \delta\rho_m}{\Delta_m \rho_o + 10^{-10}}}\f] | Buoyancy frequency over the separation (s⁻¹) | (10-2) | |
| \f[d_m = \left( \frac{c_{bi} \vert Q \vert}{N_m} \right)^{1/3}\ \mathrm{(point\ sink)}, \qquad d_m = \left( \frac{2 c_{bi} \vert Q \vert}{W N_m} \right)^{1/2}\ \mathrm{(line\ sink)}\f] | Implied zone thickness (m); \f$d_m = \infty\f$ when \f$N_m \le 10^{-10}\f$ | (10-3) | |

The upper limit \f$t\f$ is the first layer with \f$\Delta_m \ge d_m\f$, or layer 0 if none is found.
The lower limit \f$\ell\f$ is found the same way downward, or the bottom layer. \f$N\f$ is evaluated
between each candidate and the outlet layer, over their own separation, so it is implicit in the
very separation being tested; evaluating it once at column scale with the same constants inflates
the zone beyond the water column. A uniform column has no contrast and no bound: the zone extends to
the surface and the bed.

**Step 4. Position of the maximum draw.** When the zone develops freely (\f$t > 0\f$ and
\f$\ell < K - 1\f$), with \f$a = z_{c,t} - z_p\f$ and \f$c = z_p - z_{c,\ell}\f$, the velocity maximum
is displaced from the port to the elevation

| | | | |
|---|---|---|---|
| \f[z_f = z_p - c + (a + c)\, \sin^2\left( \frac{1.57\, c}{a + c} \right)\f] | Elevation of the fastest approach (Bohan and Grace, 1973, eq. 4) | (10-4) | |

and the fastest layer \f$f\f$ is the zone layer whose centre is nearest \f$z_f\f$. A symmetric zone
(\f$a = c\f$) returns the port. When the zone reaches the surface or the bed, \f$f = o\f$.

**Step 5. Weights.** A parabola in density about the fastest layer, normalized separately above and below
by the contrast at each limit:

| | | | |
|---|---|---|---|
| \f[v_m = \mathrm{clamp}\left( 1 - \left( \frac{\rho_m - \rho_f}{\Delta\rho_{\pm}} \right)^2,\ 0,\ 1 \right), \qquad \phi_m = \frac{v_m \Delta z_m}{\sum_{n=t}^{\ell} v_n \Delta z_n}, \quad t \le m \le \ell\f] | Approach velocity and layer weight | (10-5) | |

with \f$\Delta\rho_+ = \max(\vert \rho_t - \rho_f \vert, 10^{-10})\f$ for layers above \f$f\f$ and
\f$\Delta\rho_- = \max(\vert \rho_\ell - \rho_f \vert, 10^{-10})\f$ below. The limit layers themselves
receive zero weight. If every weight is zero, the whole withdrawal comes from the outlet layer. The
half-height \f$(z_{c,t} - z_{c,\ell})/2\f$ is reported by `envelopeHalfHeight()`.

In a linearly stratified column the density form and a distance form coincide; across a sharp
thermocline the density form keeps the draw inside the layer the outlet actually sits in, so a deep
port below a sharp thermocline draws no epilimnion water at all.

**Example.** A point-sink release of 10 m³/s from a port at mid-depth, tested against a candidate
layer 5 m above it that is 1.5 kg/m³ lighter than the outlet layer (\f$\rho_o = 999.7\f$ kg/m³):
\f$N = \sqrt{9.80665 \times 1.5/(5 \times 999.7)} = 0.054\f$ s⁻¹ and
\f$d = (10/0.054)^{1/3} = 5.7\f$ m. The separation 5 m is less than 5.7 m, so the zone extends beyond
that layer and the march continues. The same release through a 20 m wide slot gives
\f$d = \sqrt{2 \times 10/(20 \times 0.054)} = 4.3\f$ m, and the layer bounds the zone.

**The withdrawal angle.** The operations parser accepts `withdrawal_angle_rad` (default \f$\pi\f$, a
port in a vertical dam face; it must be positive) and stores it on the source, but the zone thickness
(10-3) does not use it: changing the angle alone does not change the withdrawal.

## 10.4 The gross-withdrawal time-step limit {#fvq_hydro_ch10_turnover}

A cell cannot release more water in one step than it holds without its scalar inventory going
negative, and a net-zero cell (inflow equal to withdrawal) can still flush its whole inventory. The
limit uses the gross withdrawal from each cell, with placements recomputed for the current state:

| | | | |
|---|---|---|---|
| \f[\Delta t_{wd} = C_r \min_{i,k} \frac{V_{i,k}}{\sum_{s \in i,\ Q_s < 0} \vert Q_s \vert\, \phi_{s,k}}\f] | Gross withdrawal limit | (10-6) | |

with \f$C_r\f$ the internal Courant number (0.5). Inflows to the same cell do not offset it, and it is
never raised to the internal step floor (5-19). It is checked when the step is chosen, again after the
operations are placed (§1.4 stage 5), and once more after the subcycle with the actual mean releases
of head-rated structures and open boundaries (stage 14, with rollback). **Example.** A cell of
500 m³ feeding a 2 m³/s withdrawal limits the step to \f$0.5 \times 500/2 = 125\f$ s.

## 10.5 Hydraulic structures {#fvq_hydro_ch10_structures}

A structure computes its discharge from the water level each time it is rated and writes it into a
paired source, which then decides where in the column the water comes from. `StructureSet::rate`
evaluates the rating laws, with \f$\eta\f$ the upstream surface (the column's external-mode surface),
\f$z_c\f$ the crest, centre or invert elevation (`crest_elevation_m`), \f$z_t\f$ the tailwater
(`tailwater_elevation_m`, default \f$-10^{30}\f$ m, free discharge), \f$C\f$ the discharge
coefficient (`coefficient`; zero selects the type default) and \f$g\f$ the configured gravity
(`InternalModeOptions::gravity`, 9.80665 m/s² by default), which the solver passes to the structures:

| Type (`type`) | Discharge magnitude | Default \f$C\f$ | Required |
|---|---|---|---|
| Weir (`weir`) | \f$C L_w H^{3/2}\f$, \f$H = \eta - z_c\f$; times \f$\left[ 1 - (h_t/H)^{3/2} \right]^{0.385}\f$ when \f$0 < h_t = z_t - z_c < H\f$; zero when \f$h_t \ge H\f$ | 1.84 (SI sharp-crested) | crest length \f$L_w\f$ (`width_m`) > 0 |
| Orifice (`orifice`) | \f$C A \gamma \sqrt{2 g \Delta H}\f$, \f$\Delta H = \eta - z_c\f$ when \f$z_t \le z_c\f$, else \f$\eta - z_t\f$ | 0.62 | area \f$A\f$ (`area_m2`) > 0 |
| Pipe (`pipe`) | \f$C A \gamma \sqrt{2 g \Delta H}\f$, \f$\Delta H = \eta - \max(z_t, z_c)\f$ | 0.80 (absorbs entrance and friction losses) | area > 0 |
| Pump (`pump`) | \f$\vert Q_{\mathrm{cap}} \vert\f$, independent of head; a withdrawal is capped at \f$(V - V_{\mathrm{dry}})/\Delta t_{\mathrm{sub}}\f$, the water above the dry depth over the substep, less the column's other releases | — | capacity (`capacity_m3_s`) ≠ 0 |

*Table 10-1 Rating laws. \f$\gamma\f$ is the gate opening (`opening`, default 1), clamped to [0, 1].
Weirs, orifices and pipes return zero when \f$\eta \le z_c\f$ or the driving head is not positive.*

The weir submergence factor is Villemonte's (1947), with exponent 1.5 for a rectangular weir (USDA
NRCS National Engineering Handbook Part 650, eq. 3-28). **Examples.** A 10 m weir with 0.5 m of head
passes \f$1.84 \times 10 \times 0.5^{1.5} = 6.51\f$ m³/s free and 5.50 m³/s with 0.25 m of tailwater
head (factor 0.845). A 2 m² gate half open under 4 m of head passes
\f$0.62 \times 2 \times 0.5 \times \sqrt{2 \times 9.80665 \times 4} = 5.49\f$ m³/s. Coefficient
dimensions differ between the laws (the weir \f$C\f$ carries m^(1/2)/s), so record the rating basis and
datum before transferring a calibrated coefficient.

**Direction.** Weirs, orifices and pipes release only. When the tailwater rises above the driving head
they close instead of reversing, because reversed flow would need a stated composition. A pump follows
the sign of its capacity: negative removes water, positive adds it with the structure's
`temperature_c` and `concentrations`.

**Schedules and level control.** With a scheduled release (`scheduled_discharge_m3_s`, or a schedule
set by an outlet group) the rating becomes a capacity: the release is
\f$\min(\mathrm{rating}, Q_{\mathrm{sched}})\f$. A negative schedule is refused ("a scheduled release
is a magnitude and cannot be negative; direction is a property of the structure, not the schedule").
With both `start_elevation_m` and `stop_elevation_m` the structure is level-controlled with a
deadband: off at the start of the run, it starts when \f$\eta \ge z_{\mathrm{start}}\f$ and stops when
\f$\eta \le z_{\mathrm{stop}}\f$, holding its state in between, so it cannot chatter every step
("the stop elevation must not exceed the start elevation, or the deadband is inverted and the structure
would chatter"). A pump without level control runs at capacity whatever the level, and can empty its
column, which stops the run (Chapter 9).

**Placement.** The paired source is placed at `crest_elevation_m` with the structure's `placement`
(default selective withdrawal) and `outlet_width_m`. A pump that adds water is placed density-matched
when its placement was left at selective withdrawal.

**Cadence: re-rating in the subcycle.** A free-surface-driven release changes on the gravity-wave time
scale. Rated once per internal step, a spillway would release for minutes at its initial head and
draw the pool below its own crest. FVQual therefore rates structures

1. at stage 4 of the step against the external surface, so placement and the withdrawal limit see a
   realistic release;
2. at the top of every external substep, through the external solver's source updater, against the
   surface as it evolves — the column totals of all sources are refreshed and each structure's
   released volume \f$\int Q\, dt\f$ is accumulated;
3. after the subcycle, by setting each structure's source to its mean release over the step,
   \f$\bar Q = \int Q\, dt / \Delta t\f$, so the internal mode moves exactly the water the free surface
   did.

The level then approaches the crest asymptotically: for a weir draining a pool of constant plan area
\f$A_p\f$, \f$A_p\, dh/dt = -C L_w h^{3/2}\f$ integrates to \f$h(t) = h_0 / (1 + C L_w \sqrt{h_0}\, t / (2 A_p))^2\f$.
The vertical placement is not recomputed in the substeps; only the column totals are.

## 10.6 Outlet groups: blending to a release temperature {#fvq_hydro_ch10_groups}

An outlet group operates several structures (`ports`, listed by structure `id`) together to meet one release demand \f$D\f$
(`demand_m3_s`) and, by default (`blend` true), a target temperature \f$T^*\f$
(`target_temperature_c`). The demand itself is an input: downstream water rights, power and flood
control set it. `OutletGroupSet::update` runs once per internal step, at stage 4 before the structures
are rated, and decides the split:

**Step 1.** For each port, the **capacity** is its rating at the column's current surface, and the **delivered
temperature** \f$T_p\f$ is the envelope-weighted mean temperature it would draw if it alone passed
the whole demand (probed with `SourceSet::withdrawalMean`, because a shut port has no envelope).

**Step 2.** With \f$D = 0\f$ every port is scheduled to zero.

**Step 3. Without blending**, the demand is shared in proportion to the capacities.

**Step 4. With blending**, among the ports with positive capacity, take the coolest port with
\f$T_p \ge T^*\f$ (warm) and the warmest with \f$T_p \le T^*\f$ (cold) — the tightest bracketing
pair, the least sensitive to error in either port's temperature. If they exist and differ, heat
conservation in the blend gives the warm fraction

| | | | |
|---|---|---|---|
| \f[f_w = \mathrm{clamp}\left( \frac{T^* - T_c}{T_w - T_c},\ 0,\ 1 \right), \qquad Q_w = f_w D, \quad Q_c = (1 - f_w) D\f] | Two-port blend (\f$f_w = 0.5\f$ if \f$T_w = T_c\f$) | (10-7) | |

Otherwise — the whole reservoir is warmer or colder than the target, or one port matches it
exactly — the single port with \f$T_p\f$ nearest \f$T^*\f$ takes the whole demand.

**Step 5. Capacity limiting.** Each port's release is limited to its capacity and written as its schedule.
The shortfall is not moved to another port; it is reported: `deliveredRelease(group)` is the sum
scheduled and `achievedTemperature(group)` the flow-weighted temperature of the scheduled release.

**Example.** Ports delivering 10 °C and 20 °C and a 14 °C target give \f$f_w = 0.4\f$: 60% of the demand
from the cold port and 40% from the warm one. If the warm port's capacity is less than its share, the
group delivers less than \f$D\f$, at a colder temperature than the target. The choice is made from the
temperatures at the start of the step; the structures then limit each port's release to its rating
inside the subcycle. Blending needs a temperature species ("temperature blending requires
temperature"); each port may belong to only one group ("a port may belong to only one group").

## 10.7 Internal transfers {#fvq_hydro_ch10_transfers}

A transfer moves water from one column to another inside the model: a pumped-storage return, a bypass,
a destratification pump. It registers two sources: an intake in `from_column` (`from_placement`, default
selective withdrawal, at `from_elevation_m`, width `width_m`) and an outfall in `to_column`
(`to_placement`, default density-matched, at `to_elevation_m`). At stage 4 of every step the pair is written together as
\f$-Q\f$ and \f$+Q\f$, so the halves cannot drift into a net source. The intake may not be
density-matched and the outfall may not be a selective withdrawal ("invalid transfer placement or
width"); a transfer to its own column, or with a negative rate, is refused.

**Composition is carried, not stated.** During transport, before each species is advected,
`TransferSet::carry` sets the outfall's value of that species to the intake's mean through the
**cached** weights of the last placement,

\f[
c_{\mathrm{out}} = \frac{\sum_k \phi^{\mathrm{in}}_k\, c_{\mathrm{from},k}}{\sum_k \phi^{\mathrm{in}}_k},
\f]

which is exactly the mixture the withdrawal removes, so constituent mass is conserved to round-off.
Recomputing the weights against newer geometry would leave a residual. Water pumped out of a 6 °C
hypolimnion arrives at 6 °C whatever the receiving column is doing; `deliveredTemperature(index)`
reports it.

The outfall's density-matched placement needs the temperature it carries, which `carry` would set
only at transport. So each placement point (stage 4 and the restatement after the subcycle) places the
sources, calls `carry` for temperature alone through the intake weights just computed, and places
them again if an outfall's temperature changed. The intake weights do not depend on the outfall, so
the second placement leaves them unchanged, and the transport-time `carry` for temperature finds the
same value. In the `Transfers` basin (22 to 8 °C over 20 m) a −1 m intake delivers about 18.7 °C,
which now settles in the layer centered at −5 m on the first step; with the 10 °C default it reached
the bed.

## 10.8 Coupled and recorded inflows

An inflow frame from a recorded file or a live donor component
(@ref fvq_engine_ch2_inflows "Engine Manual §2.7") is applied by
`Coupling::IntervalTransferReceiver::apply` for exactly the frame's interval \f$\Delta t_f\f$. Each inflow becomes a temporary source of origin *coupled*:

- discharge \f$Q = V_f / \Delta t_f\f$ from the delivered volume \f$V_f\f$ (m³);
- temperature \f$T = E_f / (V_f \rho_0 c_p)\f$ from the delivered heat \f$E_f\f$ (J relative to 0 °C),
  with \f$c_p = 4186\f$ J/(kg K) (`heatCapacity`);
- concentrations \f$m / (V_f k_u)\f$ from the delivered masses (kg), where \f$k_u\f$ is the kilograms
  per cubic meter in one of the species' units (1 for kg/m³, 10⁻³ for mg/L and g/m³, 10⁻⁶ for µg/L
  and mg/m³); every transported species must be declared, including zeros, and one in other units
  is refused;
- placement uniform, surface, bed, elevation (with `elevationM`) or density-matched; selective
  withdrawal is not accepted.

The receiver checkpoints the solver, advances the interval, and on failure restores the checkpoint
and keeps no receipt (§1.7). After a successful interval the temporary sources are removed. A frame
whose identifier was already accepted is a replay and is not applied again.

## 10.9 Assumptions and limitations

- Placement is a near-field approximation: density-matched inflow enters one layer, with no
  entrainment, plunge-point dynamics or interflow spreading model.
- The selective-withdrawal zone ignores `withdrawal_angle_rad`, and the layer weights use thickness,
  not the width of the section at that elevation, even with a storage curve.
- Inflows carry no momentum.
- Outflow structures never reverse; an orifice passes nothing while the water is below its centre.
- Outlet groups do not redistribute a shortfall, and decide the split once per internal step.

## 10.10 Verification

| Test | What it shows |
|---|---|
| `Sources.DistributionSumsToTheColumnTotal` | (10-1): the cell sources sum to the column totals |
| `Sources.PlungingInflowFindsItsNeutralLevel` | Density-matched placement finds the first layer at least as dense |
| `Sources.WithdrawalEnvelopeNarrowsWithStratification`, `Sources.AThermoclineExcludesTheEpilimnionEntirely` | The envelope narrows with contrast; a deep port below a sharp thermocline draws no epilimnion water |
| `Sources.TheZoneLimitSatisfiesThePublishedFroudeCondition` | An independent march of (10-2) and (10-3) finds the same limit; the condition holds at the limit and fails one layer inside |
| `Sources.AnAsymmetricZoneShiftsTheVelocityMaximumOffThePort`, `Sources.UnderLinearStratificationTheDrawPeaksAtThePort` | (10-4) for asymmetric zones; the peak at the port for linear stratification |
| `Sources.VolumeBudgetClosesUnderThroughflow`, `Sources.NetInflowRaisesTheSurfaceByTheRightVolume` | Volume budgets with sources |
| `Sources.InflowDeliversItsConstituentLoad`, `Sources.WithdrawalRemovesConstituentAtAmbientConcentration` | Inflow loads and ambient withdrawal |
| `GrossTurnover.*` (5 tests) | (10-6): net-zero exchange stays positive and refines to a tank solution; summed sinks bind below the hydrodynamic floor; retries do not count rejected water |
| `Structures.WeirFollowsItsRatingCurve`, `Structures.SubmergenceThrottlesAWeir`, `Structures.OrificeFollowsItsRatingCurveAndItsGate` | Table 10-1 |
| `Structures.TheSolversGravityRatesItsOrifices` | An orifice under a solver configured with \f$g = 4\f$ m/s² rates with that gravity |
| `Structures.OutletWorksDoNotRunBackwards`, `Structures.PumpHysteresisDoesNotChatter`, `Structures.GateClosureStopsTheRelease` | Direction, deadband, gate closure |
| `Structures.ReservoirDrawsDownToItsWeirCrestAndStops` | The level never passes the crest; residual below \f$10^{-10}\f$ m/s |
| `Structures.DrawdownFollowsTheClosedFormWeirLaw` | The closed-form weir drawdown within 10% after two basin transits, with the rating holding at every instant |
| `Structures.TheBasinTakesTimeToLevelBeforeTheLevelPoolLawApplies` | Before a gravity wave crosses the basin the release is below the level-pool law |
| `OutletGroups.*` (10 tests) | Schedules as capacities, the mixing law (10-7), the achieved temperature across the achievable range, unreachable targets, shortfalls, and mass consistency through a step |
| `Transfers.*` (8 tests) | Volume and constituent conservation, intake elevation, delivered water equal to the intake draw, a destratifying pump, and an outfall placed by the temperature it carries from the first step |
| `ReservoirOperations.CollocatedInletWithdrawalAndIrregularKnotsConserveIndependentLoads`, `ReservoirOperations.StructuresGroupsBoundariesAndInternalTransfersHaveSeparateBudgets` | Separate budgets by origin through the operations configuration |
| `CompletionCoupling.ConservesHeatAndSpeciesAndNeverReplaysADonorDebit`, `CompletionCoupling.InvalidFramesLeaveStateAndLedgerUntouched` | Coupled inflows conserve heat and species; invalid frames change nothing |

## 10.11 Source map

| Step | File | Function |
|---|---|---|
| Placement, weights, envelope, loads | [sources.cpp](../../../../../src/forcing/sources.cpp) | `SourceSet::distribute`, `weightsCore`, `inflowConcentration`, `scalarLoad`, `weightedMean`, `withdrawalMean` |
| Withdrawal limit | [sources.cpp](../../../../../src/forcing/sources.cpp) | `SourceSet::withdrawalTimeStep` |
| Rating laws, level control | [structures.cpp](../../../../../src/forcing/structures.cpp) | `StructureSet::rate`, `update`, `add` |
| Re-rating in the subcycle | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | source updater installed in `InternalModeSolver::initialize`; restatement in `step` |
| Outlet groups | [outletgroups.cpp](../../../../../src/forcing/outletgroups.cpp) | `OutletGroupSet::update` |
| Transfers | [transfers.cpp](../../../../../src/forcing/transfers.cpp) | `TransferSet::updateDischarges`, `carry` |
| Coupled inflows | [intervaltransfer.cpp](../../../../../src/coupling/intervaltransfer.cpp) | `IntervalTransferReceiver::apply` |
| Operations keys | [operationsconfiguration.cpp](../../../../../src/forcing/operationsconfiguration.cpp) | `Forcing::configureOperations` |
