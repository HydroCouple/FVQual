@page fvq_quality_ref_ch10_derivatives Chapter 10: Sensitivities and Derivatives

@tableofcontents

## 10.1 Purpose and scope

FVQual can compute exact derivatives of parts of its water-quality solution with respect to initial
states and parameters: how the concentrations at the end of an interval change with the concentrations
at its start, with the source concentrations, or with the constants of a reaction deck; and how a
controlled thermal column responds to its weather and mixing parameters. These derivatives serve
local uncertainty propagation, calibration gradients and sensitivity screening.

Every product is **conditional**: it differentiates the operators that were executed along one
recorded trajectory while holding fixed everything outside a declared scope — the hydraulics, layer
geometry, vertical mixing coefficients, source discharges and placements, and the time-step schedule.
None of them is an adjoint of the hydrodynamics, of the thermal reservoir, or of a coupled SWMM model.
Each refuses, with a message, a configuration it is not qualified for and an input near a branch where
the derivative does not exist.

| Product | Entry points | Differentiated inputs | Outputs | Section |
| --- | --- | --- | --- | --- |
| Passive scalar trace | `InternalModeSolver::beginScalarTrace`; C `fvq_sim_begin_scalar_trace`, `fvq_scalar_trace_*`; Python `Simulation.begin_scalar_trace`, `ScalarTrace` | initial concentration, every source concentration of every step, a vertical-diffusion multiplier | the species at every recorded step | 10.4 |
| Reactive trace | `InternalModeSolver::beginReactiveTrace`; C `fvq_sim_begin_reactive_trace`, `fvq_reactive_trace_*`; Python `ReactiveTrace` | initial pollutant and benthic concentrations, reaction constants | all of those species at every recorded step | 10.5 |
| Component step products | composition argument `conditional_species_derivatives` = 1; HydroCouple `jvp`/`vjp` | the species at the start of an update, `reaction_constants` | the species fields at the end of the update | 10.6 |
| Thermal column | `Hydro::ThermalColumnTrace`; C `fvq_column_*`; Python `ThermalColumn` | initial temperature and shear profiles, 18 weather, mixing and geometry parameters | the profiles at every step | 10.7 |
| Reference kernels | C `fvq_kernel_value`, `fvq_kernel_jvp`, `fvq_kernel_vjp` | the kernel's inputs | one value | 10.8 |

## 10.2 Products and their check

For a differentiable map \f$\mathbf y = \mathcal F(\mathbf x)\f$ with Jacobian \f$J = \partial\mathcal F/\partial\mathbf x\f$:

- the **Jacobian–vector product** (JVP, forward mode) maps an input direction \f$\dot{\mathbf x}\f$ to the
  output direction \f$\dot{\mathbf y} = J\dot{\mathbf x}\f$;
- the **vector–Jacobian product** (VJP, reverse mode, the adjoint) maps an output cotangent
  \f$\bar{\mathbf y}\f$ to the input cotangent \f$\bar{\mathbf x} = J^{\mathsf T}\bar{\mathbf y}\f$.

The two must satisfy the dot-product identity
\f$\langle\bar{\mathbf y}, J\dot{\mathbf x}\rangle = \langle J^{\mathsf T}\bar{\mathbf y}, \dot{\mathbf x}\rangle\f$,
which every test checks, and the JVP must agree with central finite differences of independent full
runs, \f$[\mathcal F(\mathbf x + \epsilon\dot{\mathbf x}) - \mathcal F(\mathbf x - \epsilon\dot{\mathbf x})]/2\epsilon\f$,
with an error falling as \f$\epsilon^2\f$. The second check matters: a JVP and VJP that are wrong in the
same way still pass the first.

## 10.3 The local tape

Products that pass through nonlinear operators (reactions, the thermal column) are computed by a small
reverse-mode tape, `Differentiation::Tape` in `src/hydro/differential.hpp`, whose lifetime is one
operator applied to one cell or one step. Each `Differentiation::Scalar` carries its value and the index
of the tape node that produced it; each node stores up to two parent indices with the local partial
derivatives. A forward sweep over the nodes gives a JVP, and a reverse sweep a VJP, for all outputs of
that local operator.

| Operation | Value | Partial derivatives |
| --- | --- | --- |
| \f$a \pm b\f$, \f$a b\f$, \f$a/b\f$ | standard | \f$(1, \pm 1)\f$, \f$(b, a)\f$, \f$(1/b, -a/b^2)\f$ |
| \f$-a\f$, \f$\vert a\vert\f$ | \f$0 - a\f$; \f$a\f$ or \f$-a\f$ by sign | \f$-1\f$; \f$\pm 1\f$ |
| \f$e^{a}\f$, \f$\ln a\f$, \f$\sin a\f$, \f$\cos a\f$ | standard | \f$e^a\f$, \f$1/a\f$, \f$\cos a\f$, \f$-\sin a\f$ |
| \f$a^{c}\f$ (constant \f$c\f$) | `std::pow` | \f$c\,a^{c-1}\f$ (0 when \f$c = 0\f$) |
| \f$a^{b}\f$ (variable \f$b\f$) | `std::pow`, requires \f$a > 0\f$ | \f$(b\,a^{b}/a,\ a^{b}\ln a)\f$ |

A non-finite value or partial derivative is refused (`nonfinite local derivative`), as are a variable
exponent on a nonpositive base (`variable exponent requires a positive base for differentiation`) and
mixing two tapes (`mixed local differentiation tapes`).

## 10.4 The passive scalar trace

### 10.4.1 Regime

The trace differentiates the actual upwind advection and implicit vertical diffusion of one passive
species over up to 10,000 recorded internal steps. It requires a Pollutant species
(`scalar trace supports passive pollutants only; temperature, salinity and age derivatives are not qualified`),
first-order upwind advection, zero horizontal diffusion and no reactions, settling, internal transfers
or open boundaries
(`scalar trace requires upwind, zero horizontal diffusion, no reactions, settling, internal transfers or open boundaries`),
positive finite cell volumes, and a step limit in [1, 10000]. Each step refuses if the species or the
clock was changed outside the solver since the last recorded step
(`recorded scalar state or clock was changed outside the solver; start a new trace`) or if the limit is
reached. Recording does not change the solution.

### 10.4.2 The recorded operator

Under those conditions one step is linear in the species and in the source concentrations. The trace
captures it as `Transport::ScalarStep`:

\f[ \mathbf C^{n+1} = \mathsf T(s)^{-1}\bigl(\mathsf A\,\mathbf C^{n} + \mathsf B\,\mathbf c^{\mathrm{src}}\bigr) , \f]

where \f$\mathsf A\f$ is the sparse advection operator — diagonal \f$V_i^{n}/V_i^{n+1}\f$, for each donor flux
the entries \f$\mp\Delta t\,F/V^{n+1}\f$ in its two cells, and for withdrawals the diagonal
\f$\Delta t\,q\,\pi/V^{n+1}\f$ (negative) — \f$\mathsf B\f$ maps each source's concentration to the cells it
enters with weight \f$\Delta t\,q\,\pi/V^{n+1}\f$, and \f$\mathsf T(s)\f$ is the tridiagonal vertical-diffusion
matrix of @ref fvq_quality_ref_ch5_transport "Section 5.10" with its off-diagonal part scaled by a
diffusion multiplier \f$s\f$: diagonal \f$1 + s(d - 1)\f$, off-diagonals \f$s\,a\f$ and \f$s\,c\f$. The recorded
baseline is \f$s = 1\f$, and the trace's `evaluate` reproduces the native states to round-off.

### 10.4.3 Products

With \f$\mathsf D = \mathsf T(1) - \mathsf I\f$, one step's JVP and VJP are

\f[ \dot{\mathbf C}^{n+1} = \mathsf T^{-1}\bigl(\mathsf A\dot{\mathbf C}^{n} + \mathsf B\dot{\mathbf c}^{\mathrm{src}} - \dot s\,\mathsf D\,\mathbf C^{n+1}\bigr), \qquad \vec{\lambda} = \mathsf T^{-\mathsf T}\bar{\mathbf C}^{n+1}, \quad \bar{\mathbf C}^{n} \mathrel{+}= \mathsf A^{\mathsf T}\vec{\lambda}, \quad \bar{\mathbf c}^{\mathrm{src}} \mathrel{+}= \mathsf B^{\mathsf T}\vec{\lambda}, \quad \bar s \mathrel{-}= \vec{\lambda}\cdot\mathsf D\,\mathbf C^{n+1} . \f]

The transpose solve matters: with unequal cell volumes the concentration diffusion matrix is not
symmetric, so a volume-weighted (inventory) observation needs the true transpose. The products take
cotangents for **every** recorded state, including the initial one, accumulated in reverse order.
Because the map is linear in \f$\mathbf C\f$ and \f$\mathbf c^{\mathrm{src}}\f$, those derivatives are exact
for any perturbation size; the multiplier enters nonlinearly through \f$\mathsf T(s)^{-1}\f$. Every
source of every step has a slot in \f$\mathbf c^{\mathrm{src}}\f$, including inactive sources and
withdrawals, whose derivatives are zero because a withdrawal leaves at the ambient value.

Completed records form an immutable linked history: a solver checkpoint shares them instead of
copying, a restore restores the recording too, and a captured trace outlives the solver. Each record
costs \f$O(\mathrm{cells} + \mathrm{faces})\f$ memory (`ScalarTrajectory::bytes`).

## 10.5 The reactive trace

### 10.5.1 Regime

The reactive trace extends the scalar trace to every non-thermal species with the reactions: it records,
per step, the transport operator of each selected species (identity for benthic stores) and an
immutable capture of the reaction step (`Kinetics::ReactionStep`: the network, registry, pre-reaction
state, derived fields, cell positions and \f$\Delta t\f$). The selected species are all species except
temperature, salinity and age; at least one is required
(`reactive trace needs at least one pollutant or MSX species`). It requires upwind advection, zero
horizontal diffusion, no settling, transfers or open boundaries, and no law that reads `__LIGHT__`
(`reactive trace requires upwind, zero horizontal diffusion, no settling, transfers, open boundaries or self-shading`
— the check refuses any light-dependent law, not only self-shading), and it refuses rate laws on
temperature, salinity or age (`reactive trace refuses temperature, salinity or age rate laws`). Changing
a constant or the state outside the solver during a trace is refused
(`reaction constants changed during a trace`, `reactive state changed outside the solver; start a new trace`).
Temperature, salinity and age are held at their native trajectories: the derivatives are conditional on
the thermal history and do not include density feedback.

### 10.5.2 Differentiating the reaction step

The map of one step is \f$\mathbf x^{n+1} = \mathcal R\bigl(\mathsf T^{-1}\mathsf A\,\mathbf x^{n}, \mathbf p\bigr)\f$, with
\f$\mathcal R\f$ the cell-wise reaction integration and \f$\mathbf p\f$ the constants. `ReactionStep::jvp` and
`ReactionStep::vjp` re-integrate each cell on a tape with an independent implementation of the same
Cash–Karp controller (`integrateLocal` in `src/kinetics/reactiontrace.cpp`), in which the step lengths are
themselves tape variables. The derivative therefore follows the executed adaptive controller, including
the dependence of accepted step lengths on the inputs, rather than a frozen schedule. Only the discrete
decisions — accept or reject a trial, clip the last step, cap growth or shrinkage, which component sets
the error maximum — are held, and the derivative is refused when any of them is within 10⁻¹⁰ relative of
its switching point (`reaction derivative refused near <name> branch`, for the branches `adaptive acceptance`,
`adaptive growth`, `adaptive shrink limit`, `adaptive final-step clipping`, and
`reaction derivative refused near an adaptive scaling/max-error branch` for ties and zero scales).

Before any product the native integration is replayed (`native reaction replay failed: <message>` if it
does not converge) and the tape's values must equal it to 2 × 10⁻¹¹ relative
(`reaction derivative operator differs from native solve`). The expression is re-evaluated on the tape
with these rules, which are stricter than the native evaluator's:

| Native behavior | On the tape |
| --- | --- |
| \f$a/0 = 0\f$ | refused (`zero reaction denominator`, and near zero `division` branch) |
| `sqrt` of a negative is 0 | refused (`negative reaction square root`); near 0, `square root` branch |
| `log` of a nonpositive number is 0 | refused (`nonpositive reaction logarithm`) |
| `abs`, `sgn`, `step` | differentiable away from 0 (`sgn` and `step` with zero derivative); refused near 0 |
| `min`, `max` | refused near a tie |
| `tan`, `asin`, `acos`, `atan` | analytic derivatives |
| `cot`, `sinh`, `cosh`, `tanh`, `coth`, `log10`, `acot` | refused (`reaction expression function is not qualified for differentiation`) |

`ReactionStep` also accepts directions for, and returns cotangents of, the five geometric inputs of a
reaction (light, depth, thickness and the surface and bed area-to-volume factors, field-major); the
trajectory passes zero geometry directions, so the component and C API do not expose them.

### 10.5.3 Products over the trajectory

`ReactiveTrajectory::jvp` propagates a tangent step by step: each species' tangent through its recorded
transport with zero source direction, then all species together through the reaction JVP with the
constants' direction. `ReactiveTrajectory::vjp` runs the steps in reverse: reaction VJP (accumulating
the constants' cotangent), then each species' transport transpose. States are selected-species-major
within each recorded time.

## 10.6 Derivatives through the component

Setting the composition argument `conditional_species_derivatives` to 1 (default 0; anything else is
refused with `conditional_species_derivatives needs one value: 0 or 1`):

1. forces first-order upwind advection for the run (Section 5.5), since the traces are qualified only
   for it;
2. at `prepare()`, starts and ends a reactive trace to prove the configuration is supported; an
   unsupported one fails `prepare()` with `configuring derivatives: <reason>` (for example, a positive
   `horizontal_diffusivity_m2_s`);
3. declares the `Differentiable` capability, the layered output of each selected species as a
   differentiable output and state, and `reaction_constants` as the differentiable argument when the
   deck has constants;
4. at each `update()`, records a reactive trace over that update's internal steps (at most 10,000).

After an update, `jvp` and `vjp` differentiate that most recent update (one coupling interval). A JVP
takes seeds with role `StateBefore` on species outputs and `Argument` on `reaction_constants`, and writes
results with role `Output` or `StateAfter`; a VJP takes `Output`/`StateAfter` seeds and writes
`StateBefore` and `Argument` results. All entries are validated before any result is written, so a
failure leaves the result buffers untouched. The messages are
`no supported most-recent FVQual step to differentiate`, `state changed since linearization; run update again`,
`invalid derivative result/seed role`, `only initial species and kinetic constants are differentiated`,
`item is not a declared differentiable FVQual species`, `duplicate differential entry` and
`nonfinite derivative seed`.

A whole-run gradient chains these per-interval products. The HydroCoupleSDK differentiable workflow does
this with the component's checkpoints (`saveState`, `restoreState`), replaying intervals as its
checkpoint policy requires; `verification/reactive_sdk_review.cpp` exercises it on a synthetic receiving
basin fed by recorded inflows.

## 10.7 Thermal column derivatives

The controlled column of @ref fvq_quality_ref_ch4_thermal_column "Section 4.8" is differentiated through
its independent single-column step, which was qualified against the native solver to 2 × 10⁻¹⁰ when the
trace was built.

- **JVP.** For each step a fresh tape takes the state and the 18 parameters as inputs, runs the
  step on `Differentiation::Scalar` values, and pushes the tangent through. The state reached is checked
  against the native baseline by two checksums (\f$\sum_i (i+1)x_i\f$ and \f$\sum_i x_i^2\f$) to
  2 × 10⁻⁹ relative (`thermal column replay does not match its native baseline`).
- **VJP.** The forward run stores checkpoints every `checkpointStride` steps (default
  \f$\lceil\sqrt N\rceil\f$ for \f$N\f$ steps). The reverse sweep processes the blocks from last to first:
  it recomputes the states of a block from its checkpoint with the double-precision step (each validated),
  then reverses through the block with a per-step tape, accumulating parameter cotangents. Memory is
  \f$O(\sqrt N)\f$ states; `ColumnPullback` reports `recomputedSteps`, `peakTapeNodes` and `peakBlockStates`.
  This is uniform checkpointing in the sense of Griewank and Walther (2008).
- **Refusals.** A run that met a non-smooth branch — the density clamp, a cloud fraction at 1, a zero
  wind with a linear wind function, \f$\vert N^2\vert < 10^{-11}\f$, or shear at its floor — refuses both
  products (`thermal derivative refused near a density/mixing/clamp branch; use full-run ensembles`);
  forward evaluation still works, so an ensemble of full runs can replace the local derivative.

`evaluate` always runs the real solver; the derivatives are local to the baseline.

## 10.8 Reference kernels

Three closed-form kernels with analytic derivatives give an embedding program a known oracle for its own
derivative plumbing:

| Kernel | Inputs \f$\mathbf x\f$ | Value | Gradient |
| --- | --- | --- | --- |
| `FVQ_KERNEL_DECAY` | \f$(C, k, \Delta t)\f$ | \f$y = C e^{-k\Delta t}\f$ | \f$(e^{-k\Delta t},\ -\Delta t\,y,\ -k\,y)\f$ |
| `FVQ_KERNEL_COLUMN_HEAT` | \f$(T, q, \Delta t, h, \rho, c_p)\f$ | \f$y = T + q\Delta t/(h\rho c_p)\f$ | \f$(1,\ \Delta t/(h\rho c_p),\ q/(h\rho c_p),\ -\delta/h,\ -\delta/\rho,\ -\delta/c_p)\f$, \f$\delta = y - T\f$ |
| `FVQ_KERNEL_MIX` | \f$(V, C, V_{\mathrm{in}}, M)\f$ | \f$y = (VC + M)/(V + V_{\mathrm{in}})\f$ | \f$((C - y)/V_t,\ V/V_t,\ -y/V_t,\ 1/V_t)\f$, \f$V_t = V + V_{\mathrm{in}}\f$ |

Inputs must be finite, the decay rate and duration nonnegative, depth, density and heat capacity
positive, and the volumes nonnegative with a positive total.

## 10.9 Assumptions and limitations

- All products are conditional on the executed hydraulics, geometry, mixing, placement and step
  schedule; none differentiates the hydrodynamics or the coupling to SWMM.
- Scalar and reactive traces require upwind advection and exclude horizontal diffusion, settling,
  internal transfers, open boundaries and light-dependent laws.
- Temperature, salinity and age are never differentiated through the reactive trace.
- The component differentiates one coupling interval at a time; whole-run gradients need a
  differentiable workflow.
- Seven expression functions (`cot`, `sinh`, `cosh`, `tanh`, `coth`, `log10`, `acot`) are refused on
  the tape; the native step evaluates them (@ref fvq_quality_ref_ch7_reactions "Section 7.6.3").

## 10.10 Verification

| Test or review | What it shows |
| --- | --- |
| `ScalarTrace.ActualMixedMeshForwardAndWholeRunDirectionalSweep` (`tests/test_scalartrace.cpp`) | On a mixed mesh the trace replays the native states to 2 × 10⁻¹⁵; the JVP matches central differences of full runs with error below \f$0.03\epsilon^2\f$ + 2 × 10⁻⁹; the dot-product identity holds to 2 × 10⁻¹⁴; a deliberately wrong source sign fails the whole-run oracle although it would pass a dot test |
| `ScalarTrace.IndependentTwoBoxImplicitDerivativeAndTangentMass` | Two boxes of 160 and 80 m³: derivatives against a hand solution to 2 × 10⁻¹⁵, tangent inventory conserved, and the volume-weighted pullback (160, 80) |
| `ScalarTrace.CheckpointHistoryReplayAndSnapshotLifetime`, `ScalarTrace.UnsupportedMutationAndStepLimitRefusedBeforeAdvance`, `ScalarTrace.CoupledIntervalLoadGradientAndRollbackHistory` | Shared history across checkpoints, refusals before any state changes, and gradients of a coupled inflow's load |
| `ReactiveTrace.NativeMixedMeshMultispeciesEpsilonSweepAndAdjoint` (`tests/test_reactivetrace.cpp`) | Replay to 2 × 10⁻¹³; JVP against central differences with error below \f$3\times10^{-3}\epsilon^2\f$ + 2 × 10⁻⁸; dot-product identity to 2 × 10⁻¹²; adaptive stages present in the reverse operator |
| `ReactionTrace.IndependentDecayAndScopedGeometryDerivatives` | Decay derivatives \f$e^{-5}\f$ and \f$-50\,C\,e^{-5}\f$ against closed forms, and the geometry cotangents of a scoped law |
| `ReactiveTrace.CheckpointRestoreRefusalsAndUnchangedForwardState`, `ReactionTrace.AdaptiveControllerTieRefusesLocalGradientAndPreservesNativeEvaluation` | Refusals (temperature laws, branches, ties) without changing the forward state |
| `FVQualDifferentiation.NativeSdkEveryStepAndLogarithmicReplayMatchIndependentRuns` (`tests/test_fvqualdifferentiation.cpp`) | Through the HydroCouple workflow, every-step and logarithmic checkpoint policies give the same gradients, matching finite differences of independent runs |
| `FVQualDifferentiation.StepProductsRespectRolesStridesAndAtomicFailure`, `FVQualDifferentiation.DefaultOffUnsupportedConfigurationsAndReinitialization` | Roles, strided buffers, atomic failure, default off, refusal of horizontal diffusion and unknown constants |
| `ThermalColumn.*` (`tests/test_thermalcolumn.cpp`) | JVP against central differences for \f$\epsilon\f$ from 10⁻² to 10⁻⁵; the dot-product identity to 2 × 10⁻¹²; checkpoint strides 1 and 7 agreeing to 2 × 10⁻¹⁰; a closed-form depth derivative of a fully mixed column |
| `verification/scalar_derivative_review.cpp`, `verification/scalar_uncertainty_review.py`, `verification/reactive_sdk_review.cpp`, `verification/reactive_uncertainty_review.py`, `verification/thermal_uncertainty_review.py` | Review drivers for the scalar, reactive and thermal products, including derivative-based uncertainty against full native runs; each file's header states its scope and what it does not claim |

## 10.11 Source map

| Step | File | Function |
| --- | --- | --- |
| Local tape | `src/hydro/differential.hpp` | `Tape::jvp`, `Tape::vjp`, `Tape::op` |
| Scalar trace | `src/transport/scalartrace.cpp` | `ScalarStep::capture`, `ScalarTrajectory::evaluate`, `ScalarTrajectory::jvp`, `ScalarTrajectory::vjp` |
| Reaction step | `src/kinetics/reactiontrace.cpp` | `ReactionStep::capture`, `ReactionStep::evaluate`, `ReactionStep::jvp`, `ReactionStep::vjp` |
| Reactive trajectory | `src/transport/reactivetrace.cpp` | `ReactiveTrajectory::evaluate`, `ReactiveTrajectory::jvp`, `ReactiveTrajectory::vjp` |
| Recording in the step | `src/hydro/internalmode.cpp` | `InternalModeSolver::beginScalarTrace`, `InternalModeSolver::beginReactiveTrace`, `InternalModeSolver::transportScalars` |
| Component products | `src/component/fvqualdifferentiation.cpp` | `FVQualComponent::configureDifferentiation`, `FVQualComponent::differential` |
| Thermal column | `src/hydro/thermalcolumn.cpp` | `ThermalColumnTrace::jvp`, `ThermalColumnTrace::vjp` |
| C entry points | `src/capi/capi_differentiation.cpp`, `src/capi/capi_reactive.cpp`, `src/capi/capi_column.cpp` | `fvq_kernel_value`, `fvq_sim_begin_scalar_trace`, `fvq_sim_begin_reactive_trace`, `fvq_column_jvp` |
