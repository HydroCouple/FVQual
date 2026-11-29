@page fvq_quality_ref_ch6_settling Chapter 6: Settling and Bed Exchange

@tableofcontents

## 6.1 Purpose and scope

Algae, detritus and suspended solids sink. In a reservoir that is how the surface layer clears after
a bloom, how the light field recovers, and how organic matter reaches the sediment to exert oxygen
demand. FVQual moves particulate species downward relative to the water with a per-species settling
velocity, solved implicitly column by column, and hands what leaves the water column to an optional
benthic species that stores it per unit area. This chapter documents that operator, the benthic store,
and how the store exchanges with the water through bed-scoped rate laws.

Settling is not part of the vertical advection field. The mode-split hydrodynamics diagnoses one
vertical volume flux per interface from continuity, shared by every species, and the consistency of
the whole scheme depends on that sharing; a settling velocity is per species, so it is a separate
operator, as in CE-QUAL-W2.

## 6.2 Inputs

| What | Where | Units | Default | Valid range |
| --- | --- | --- | --- | --- |
| Settling velocity of a species | `[SETTLING]` deck row `species velocity [receiver]` (@ref fvq_engine_ch2_reaction_deck "Engine Manual, Section 2.6"); templates' `settlingVelocityPerDay`, `algalSettlingPerDay` | m/s (deck); m/day (templates) | 0 (does not settle) | ≥ 0 |
| Benthic receiver | third field of the `[SETTLING]` row; templates' `benthicId`, `algaeBenthicId` | a `BENTHIC` species, mass per area | none (mass leaves the model) | must be benthic |

The velocity field of a deck row is a numeric expression without spaces, so a velocity quoted per day
is written `1.0/86400`. The deck's species must be declared in `[SPECIES]`; a receiver needs the
`BENTHIC` qualifier there.

Configuration refuses, with these messages:

- a negative velocity: `settling velocity must be non-negative; buoyant rise is not modeled here`;
- settling of a benthic species: `species '<id>' is benthic and already on the bed; it cannot settle`;
- a transported receiver:
  `'<id>' is transported, so material settled into it would be advected away again; a benthic receiver must be a bed species (BENTHIC in a deck)`;
- an unknown species or receiver: `settling refers to species '<id>', which is not registered` and
  `settling refers to benthic species '<id>', which is not registered`.

## 6.3 Governing equation

For a particulate concentration \f$C\f$ (mass per volume) with downward settling velocity \f$w_s\f$
(m/s), settling is the vertical flux \f$-w_s C\f$ (upward positive), so in a column whose horizontal
area \f$A(z)\f$ varies with elevation \f$z\f$,

\f[ \frac{\partial (A C)}{\partial t} = \frac{\partial}{\partial z}\bigl(A\,w_s\,C\bigr) - w_s\,C\,\frac{\mathrm{d}A}{\mathrm{d}z} , \f]

where the last term is the material intercepted by the sloping banks: particles falling through a
narrowing column strike the projected bank area. At the bed the downward flux \f$w_s C\f$ leaves the
water column. In a prismatic column \f$\mathrm{d}A/\mathrm{d}z = 0\f$ and the equation reduces to
\f$\partial C/\partial t = \partial(w_s C)/\partial z\f$.

## 6.4 Discretization

`Transport::SettlingSet::apply` settles each species with \f$w_s > 0\f$ by an implicit first-order upwind
step. Settling is downward only, so upwinding takes every cell's inflow from the cell above, the
system is lower triangular, and one forward substitution from the surface down solves it exactly —
the same cost as an explicit update.

### 6.4.1 Prismatic columns

For layer \f$k = 0, \dots, L-1\f$ with thickness \f$h_k\f$ and Courant number
\f$\mu_k = w_s\Delta t/h_k\f$:

\f[ C_k^{n+1} = \frac{C_k^{*} + \mu_k\,C_{k-1}^{n+1}}{1 + \mu_k}, \qquad C_{-1}^{n+1} \equiv 0 , \f]

where \f$C^{*}\f$ is the concentration after transport. Layers of zero thickness are skipped and pass the
value from above through. The mass per unit area leaving the bed layer is
\f$w_s\Delta t\,C_{L-1}^{n+1}\f$ (for example g/m³ × m/s × s = g/m²), and the column delivers
\f$w_s\Delta t\,C_{L-1}^{n+1} A_c\f$ to the bed.

**Worked example.** A 1 m layer with no input from above, \f$w_s = 0.001\f$ m/s and
\f$\Delta t = 100\f$ s has \f$\mu = 0.1\f$, so one step leaves \f$1/1.1 = 0.909\f$ of the starting
concentration, and the remaining 9.1 % exits through the bottom. The discrete scheme is not the
exponential \f$e^{-0.1} = 0.905\f$; that difference is the first-order time error.

### 6.4.2 Columns with hypsography

With interface areas \f$A_k\f$ (top of layer \f$k\f$) and \f$A_{k+1}\f$ (its bottom), cell volume \f$V_k\f$
and incoming mass \f$M_k\f$ from the layer above (\f$M_0 = 0\f$), the sweep is

\f[ C_k^{n+1} = \frac{V_k C_k^{*} + M_k}{V_k + w_s\Delta t\,A_k}, \qquad M_{k+1} = w_s\Delta t\,A_{k+1}\,C_k^{n+1}, \qquad B_k = w_s\Delta t\,(A_k - A_{k+1})\,C_k^{n+1} . \f]

Particles leave layer \f$k\f$ at the rate \f$w_s A_k C_k\f$ through its top area; the part that falls
through the lower interface, \f$M_{k+1}\f$, enters the layer below, and the part \f$B_k\f$ that falls on
the projected banks is deposited. The column's deposit is \f$\sum_k B_k + M_L\f$. Cells of nonpositive
volume are skipped.

**Worked example.** Two 2 m layers of a column whose area tapers from 100 m² at the surface through
60 m² to 20 m² at the bed (volumes 160 and 80 m³), \f$C^{*} = 1\f$ kg/m³ in both,
\f$w_s = 1\f$ m/s, \f$\Delta t = 1\f$ s: the surface layer becomes \f$160/260 = 8/13\f$ kg/m³, the bed layer
\f$(80 + 60\cdot 8/13)/140 = 76/91\f$ kg/m³, and \f$6800/91 = 74.7\f$ kg is deposited, which with the
remaining water mass is the initial 240 kg exactly
(`Hypsography.SettlingAccountsForProjectedBanksAndTheBottom`).

### 6.4.3 Properties

Every coefficient of the substitution is positive, so no time step can drive a concentration
negative, and there is no stability restriction: an explicit scheme would need \f$w_s\Delta t < h\f$,
and the binding case is a thin surface sigma layer, not a fast particle (a 0.1 m layer and
10 m/day would cap an explicit step near 900 s). What leaves the water column telescopes exactly to
what is handed to the bed. The cost is numerical diffusion: implicit first-order upwinding smears a
settling front more than the same scheme explicit. For velocities of order a meter a day acting on
smooth profiles that cost is small, and the scheme is first order in the discretization
(Section 6.8).

## 6.5 The benthic store

A benthic species (`SpeciesKind::MsxBenthic`, declared `BENTHIC` in a deck) is mass per unit area of
the column's bed interface \f$A_{c,L}\f$, the deepest area of the storage curve, for example g/m² or
kg/m². On a prismatic column \f$A_{c,L} = A_c\f$, the plan area of the mesh face. It is stored in the
bottom cell of each column; the values of the other cells of that species are unused. It is not
transported. Its inventory is \f$\sum_c C_{c,L-1}\,A_{c,L}\f$.

With a receiver, the settling operator adds the column's deposit divided by \f$A_{c,L}\f$ to the
receiver in the bottom cell:

\f[ C^{\mathrm{bed}}_{c} \mathrel{+}= \frac{1}{A_{c,L}}\Bigl(\sum_k B_k + M_L\Bigr) \ \mathrm{(hypsography)}, \qquad C^{\mathrm{bed}}_{c} \mathrel{+}= w_s\Delta t\,C_{L-1}^{n+1} \ \mathrm{(prism)} . \f]

Bank interception and bottom deposition enter the same aggregate store, expressed per unit bed
interface area; there are no bank-specific sediment compartments, and a bed rate law sees one value
per column. The bed interface is the area through which a `BED` law on water exchanges with the store
(Section 6.6), so one area serves both sides. On a storage curve the store's value for a given mass is
therefore \f$A_c/A_{c,L}\f$ times what a plan-area store would hold: zero- and first-order mass dynamics
are unaffected, but a law with a threshold on the store's value should be written with that in mind. The water species and its receiver must be on the same mass basis for the ledger to cancel:
g/m³ settling into g/m², or kg/m³ into kg/m².

Without a receiver the deposited mass leaves the model. It is not hidden: `SettlingSet::deliveredToBed`
and `SettlingSet::lostToBed` accumulate it per species, and the ledger's `budget_<id>_settling` shows it
as a negative term.

## 6.6 Exchange between the bed and the water

The settling operator only moves material down. Any other exchange between a benthic store and the
water — resuspension, release of dissolved nutrients, sediment oxygen demand, burial — is written as
rate laws (@ref fvq_quality_ref_ch7_reactions):

- a law on a benthic species acts only in bed cells and is in the store's own areal units per second;
  no conversion is applied, and a `SURFACE` scope is refused
  (`a benthic inventory rate cannot be surface-scoped`);
- a `BED`-scoped law on a water species is an areal flux (mass per area per second) that the engine
  converts to a concentration rate with the bed interface area over the cell volume.

A pair of laws that carry the same areal flux with opposite signs moves mass between store and water
without creating any. For example, first-order release of a stored nutrient `SED` (g/m²) into
dissolved `P` (g/m³) at rate `kr`:

```text
[RATES]
SED  BED  0 - kr * SED
P    BED  kr * SED
```

The pair conserves on every column. The `BED` law on `P` is converted with the bed interface area
\f$A_L\f$, and the store's inventory is per unit of the same area, so the water gains
\f$k_r\,\mathrm{SED}\,A_L\f$ per second and the store loses the same: the sum
\f$V_{L-1} C_P + A_L\,\mathrm{SED}\f$ is a linear invariant of the cell's equations, which the
Runge–Kutta integrators preserve to round-off. With a store per unit plan area, as before, the store
lost \f$k_r\,\mathrm{SED}\,A_c\f$ instead: in the tapered test column (\f$A_c = 5000\f$ m², \f$A_L = 20\f$ m²,
\f$k_r = 0.01\f$ s⁻¹, 10 s) 475.8 kg against the water's 1.90 kg, while each species' own ledger still
closed.

## 6.7 Order of operations and accounting

Settling runs after transport and the surface heat update and before the reactions
(@ref fvq_quality_ref_ch1_overview "Section 1.4"), so a bed rate law acts on material that arrived in
the same step. The solver measures every species' total before and after the operator and adds the
difference to the ledger's settling term; with a receiver the water species' term is negative and the
receiver's positive, and on the same mass basis they cancel. `InternalModeSolver::step` times the
operator in `StepProfile.settling`.

## 6.8 Assumptions and limitations

- **Constant velocity per species.** No dependence on temperature, viscosity, density or particle size;
  no flocculation or hindered settling.
- **Downward only.** Buoyant rise is refused, because the forward substitution assumes a downward flux.
- **First-order** in space and time; a settling front diffuses numerically.
- **No resuspension operator.** Bed-to-water exchange must be written as rate laws (Section 6.6).
- **One aggregate store per column** regardless of where along the banks material lands, and bed
  rate laws see only the deepest interface area, not the sloped bank contact.
- **A store needs the bottom cell.** The store's value lives in the bed layer's cell; reading the other
  cells of a benthic species gives meaningless zeros.

## 6.9 Verification

| Test (`tests/test_settling.cpp` unless noted) | What it shows |
| --- | --- |
| `Settling.WaterPlusSedimentIsConservedExactly` | Water plus bed mass equals the initial mass to 10⁻¹² after every step, and the delivered tally equals the store |
| `Settling.WithNoReceiverTheLossIsReportedRatherThanHidden` | Without a receiver the loss equals `lostToBed` to 10⁻¹² |
| `Settling.PositiveAndConservativeFarBeyondTheExplicitStabilityLimit` | At a hundred times the explicit limit the column stays positive and closed and is nearly swept out |
| `Settling.ASingleLayerFollowsTheSchemesClosedForm` | One layer follows \f$C_0/(1 + w\Delta t/h)^N\f$ to 10⁻¹² |
| `Settling.TheProfileTranslatesAtTheSettlingVelocity` | A blob's centroid descends at \f$w_s\f$; the error halves with the discretization (ratio between 1.6 and 2.6: first order) |
| `Settling.MaterialMovesDownwardAndNotUpward`, `Settling.ASpeciesWithNoVelocityDoesNotMove`, `Settling.MisconfigurationIsRefused` | Direction, inertness of dissolved species, and the refusals of Section 6.2 |
| `SettlingSolver.SettlingRunsInTheStepAndKeepsTheBudgetClosed` | Through the solver, with the ledger closed |
| `Hypsography.SettlingAccountsForProjectedBanksAndTheBottom` (`tests/test_hypsography.cpp`) | The tapered two-layer example of Section 6.4.2 to 10⁻¹², with and without a receiver |
| `Hypsography.BenthicInventoryRatesRetainArealUnitsAndActOnlyAtBed` | A benthic rate acts only in the bed cell and keeps areal units; the inventory is its value times the 20 m² bed interface |
| `Hypsography.ABedExchangePairConservesOnATaperedColumn` | The release pair of Section 6.6 on the tapered column: the water's gain equals the store's loss to 10⁻⁹ of the store, and the two reaction terms sum to zero |
| `ReservoirOperations.HeatTermsAndSettlingBedBasisCloseWithScheduledWeatherAndReactions` (`tests/test_operations.cpp`) | From a composition, `budget_particles_settling` + `budget_sediment_settling` = 0 to 10⁻¹² and both residuals close |

## 6.10 Source map

| Step | File | Function |
| --- | --- | --- |
| Sweep, deposit, receiver, tallies | `src/transport/settling.cpp` | `SettlingSet::apply`, `SettlingSet::deliveredToBed`, `SettlingSet::lostToBed` |
| Configuration and refusals | `src/transport/settling.cpp` | `SettlingSet::setVelocity`, `SettlingSet::setBenthicReceiver` |
| From a deck | `src/kinetics/reactionfile.cpp` | `ReactionFile::configure` |
| From templates | `src/kinetics/templates.cpp` | `FirstOrderDecayTemplate::configure`, `DissolvedOxygenTemplate::configure` |
| In the step, with the ledger | `src/hydro/internalmode.cpp` | `InternalModeSolver::step`, `InternalModeSolver::totalSpeciesMass` |
