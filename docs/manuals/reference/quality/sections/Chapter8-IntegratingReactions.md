@page fvq_quality_ref_ch8_integration Chapter 8: Integrating Reactions

@tableofcontents

## 8.1 Purpose and scope

This chapter documents how FVQual advances the reaction network of
@ref fvq_quality_ref_ch7_reactions over one internal step: where the reaction step sits in the operator
split, the local ordinary differential equation (ODE) system solved in each cell, the embedded
Cash–Karp Runge–Kutta method that solves it, its step-size and error control, and what happens when it
fails. The integrator is FVQual's copy of OpenSWMM's `OdeSolver`, which follows SWMM's `odesolve.c`;
its controller constants are those of Press et al. (1992). The derivative of this step with respect to
its inputs is in @ref fvq_quality_ref_ch10_derivatives.

## 8.2 Operator splitting

Within an internal step of length \f$\Delta t\f$ the reactions run after transport, the surface heat
update and settling, and before the final density update (@ref fvq_quality_ref_ch1_overview "Section 1.4").
This is a first-order Lie split: the reaction sub-problem starts from the transported, settled field
and its result is the end-of-step state. The splitting error is \f$O(\Delta t)\f$ and is separate from
the integrator's error. The integrator meets its tolerance for the reaction sub-problem whatever
\f$\Delta t\f$ is, so a fast reaction costs integration steps rather than shortening the model's time
step, but successful reaction substeps do not establish convergence of the split. To check it, repeat
a run with a smaller `maximum_time_step_s` and compare the ledger and the fields.

## 8.3 The local problem

In each cell \f$i\f$ the integrated state \f$\mathbf y\f$ is the vector of species that carry at least one
rate law, in the order they first appear in the network (`reactingSpecies()`). All other
species, the three derived fields and the constants are frozen at their values when the reaction step
begins. The system is

\f[ \frac{\mathrm d\mathbf y}{\mathrm d t} = \mathbf f(\mathbf y), \qquad \mathbf y(0) = \mathbf y^{*}_i, \qquad t \in [0, \Delta t] , \f]

where each component of \f$\mathbf f\f$ is the scoped sum of Section 7.3, evaluated by refreshing the
reacting entries of the cell's variable table from the current \f$\mathbf y\f$ and evaluating every
applicable law. The system has no explicit time dependence: forcing that changes during the step
(meteorology, light) is held at its value for the step. The cells are independent, so the loop over
cells runs in parallel, each thread with its own variable and state slices; the workspace grows if an
embedding program raises the thread count after compilation.

## 8.4 The Cash–Karp method

One trial step of length \f$h\f$ from \f$\mathbf y_n\f$ evaluates six stages,
\f$\mathbf k_m = \mathbf f\bigl(\mathbf y_n + h\sum_{l<m} a_{ml}\mathbf k_l\bigr)\f$, with the tableau of
Cash and Karp (1990):

| \f$m\f$ | \f$c_m\f$ | \f$a_{m1}\f$ | \f$a_{m2}\f$ | \f$a_{m3}\f$ | \f$a_{m4}\f$ | \f$a_{m5}\f$ | \f$b_m\f$ (5th order) | \f$b^{*}_m\f$ (4th order) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 0 | | | | | | 37/378 | 2825/27648 |
| 2 | 1/5 | 1/5 | | | | | 0 | 0 |
| 3 | 3/10 | 3/40 | 9/40 | | | | 250/621 | 18575/48384 |
| 4 | 3/5 | 3/10 | −9/10 | 6/5 | | | 125/594 | 13525/55296 |
| 5 | 1 | −11/54 | 5/2 | −70/27 | 35/27 | | 0 | 277/14336 |
| 6 | 7/8 | 1631/55296 | 175/512 | 575/13824 | 44275/110592 | 253/4096 | 512/1771 | 1/4 |

The step advances with the fifth-order combination and estimates its error from the difference
between the two embedded solutions:

\f[ \mathbf y_{n+1} = \mathbf y_n + h\sum_m b_m\mathbf k_m, \qquad \vec{\epsilon} = h\sum_m (b_m - b^{*}_m)\,\mathbf k_m . \f]

The method is explicit: each stage costs one evaluation of every applicable rate law in the cell.

## 8.5 Error and step-size control

At the start of each accepted step the controller sets the scale of each component and the error
measure

\f[ s_j = \vert y_j\vert + \vert h\,f_j(\mathbf y_n)\vert + 10^{-30}, \qquad E = \frac{1}{\varepsilon}\max_j \frac{\vert\epsilon_j\vert}{s_j}, \qquad \varepsilon = 10^{-8} , \f]

a relative error per step with a floor tied to the step's own change; the tiny constant only prevents
division by zero. The relative tolerance \f$\varepsilon = 10^{-8}\f$ is fixed (`kTolerance` in
`src/kinetics/reactionnetwork.cpp`) and cannot be set from an input.

- **Rejection.** If \f$E > 1\f$ the trial is discarded and retried with
  \f$h \leftarrow \max\bigl(0.9\,h\,E^{-1/4},\ 0.1\,h\bigr)\f$: shrink by at most a factor of ten.
  If \f$t + h = t\f$ in floating point the step has underflowed and the integration fails.
- **Acceptance.** If \f$E \le 1\f$ the step is taken and the next trial is
  \f$h \leftarrow 0.9\,h\,E^{-1/5}\f$ when \f$E > 1.89\times 10^{-4}\f$, and \f$5h\f$ otherwise: grow by
  at most a factor of five (1.89 × 10⁻⁴ \f$\approx (5/0.9)^{-5}\f$).
- **Start and end.** The first trial step is the whole interval, \f$h = \Delta t\f$; the controller shrinks
  it as far as the network needs. A trial that would pass the end is cut to end exactly at
  \f$\Delta t\f$.
- **Limit.** At most 10,000 accepted steps (`MAXSTP`) per cell per internal step. Rejected trials
  within an accepted step are bounded only by the underflow test.

For a linear decay \f$\mathrm dC/\mathrm dt = -kC\f$ that is smooth and slow against \f$\Delta t\f$, the
first trial usually passes and the cell costs one six-stage step. A transient that is fast against
\f$\Delta t\f$ costs as many steps as its accuracy and the method's stability require.

## 8.6 Failure

The integration of a cell fails when it underflows or needs more than 10,000 accepted steps. On
failure the integrator does **not** write its partial result: every reacting species of that cell
keeps its pre-reaction (transported and settled) value, the cell is counted in
`ReactionDiagnostics.unconvergedCells`, and `ReactionNetwork::integrate` still returns success. The
step continues, nothing is printed, and the composition component does not surface the count. The
reaction ledger simply records no change for that cell.

The explicit method limits how stiff a network can be. For a decay rate \f$k\f$ the stable step is of
order \f$1/k\f$, so a cell needs roughly \f$k\,\Delta t\f$ steps divided by a small constant; with the
10,000-step limit, rates with \f$k\,\Delta t\f$ beyond a few times 10⁴ fail. A check run in this
edition's artifacts integrated, in one cell over one 1 s step, a species decaying at
\f$k = 10^{6}\f$ 1/s and a second at \f$k = 0.1\f$ 1/s. Both ended at their initial value of 1 —
including the mild species, whose correct value is \f$e^{-0.1} = 0.905\f$ — because the stiff species made
the cell's joint integration fail. Fast equilibria (acid–base, sorption) written as forward and
backward rates are the usual source of such stiffness; write them as algebraic partitions in the laws
instead, or keep their rates within the limit.

A law that produces NaN (Section 7.6.3) does not fail. The error maximum is taken with `err > errmax`,
which is false for NaN, so a NaN error leaves \f$E\f$ at its previous value, the step is accepted, and
the NaN is written to the state, where transport carries it to the neighboring cells. A check run in
this edition's artifacts with the rate `(0 - 1) ^ 0.5` ended with the species, its inventory and its
ledger terms all `nan` and the run's exit status 0. Guard the base of a fractional power, for example
`max(x, 0) ^ 0.5`, and the arguments of `asin` and `acos`.

## 8.7 Positivity

The integrator does not enforce positivity, and the network does not clamp. A law that drives a species
below zero (a zero-order sink, or a first-order law whose fast transient overshoots) produces a
negative value that stays in the state and is reported by `ReactionDiagnostics.minimumValue` and
`negativeCells`. A clamp would hide the cause and break the mass balance. Write sinks that vanish with
their substrate (for example \f$-k\,C\f$, or a Monod factor \f$C/(K + C)\f$) where the species must stay
nonnegative.

## 8.8 Cost and parallelism

Each accepted step costs six evaluations of \f$\mathbf f\f$ (one at its start, which also sets the scale,
and five stages), and each rejected trial five more. `StepProfile.reactions` accumulates the wall time of the
reaction phase (the solver's `profile()`). The integration is per cell and independent, so it
parallelizes over cells (`FVQual_PARALLEL_FOR_CLAUSES` with min and sum reductions for the
diagnostics); the ODE workspace is thread-local.

## 8.9 Assumptions and limitations

- Lie splitting, first order in \f$\Delta t\f$; no Strang symmetrization.
- Explicit integration with a fixed tolerance of 10⁻⁸; very stiff networks fail (Section 8.6).
- Failed cells are left unreacted without a warning, and a NaN rate is accepted and propagates.
- No positivity preservation.
- Forcing and non-reacting species are frozen through the reaction step.

## 8.10 Verification

| Test | What it shows |
| --- | --- |
| `KineticsOde.ExponentialDecayMatchesItsClosedForm` (`tests/test_kinetics_numerics.cpp`) | \f$k = 0.35\f$ 1/s over 6 s: \f$C_0 e^{-kt}\f$ to 10⁻⁷ relative |
| `KineticsOde.ACoupledPairMatchesItsAnalyticalSolution` | Sequential decay A → B → C: both analytic curves to 10⁻⁷ and the total to 10⁻⁸ at every time |
| `KineticsOde.AStiffPairIsIntegratedWithoutBlowingUp` | Rates 500 and 0.1 1/s over 5 s: the step shrinks through the transient and opens up, and the slow species matches the sequential-decay solution |
| `KineticsOde.AnExpressionDrivenRateIntegratesCorrectly` | A parsed rate expression drives the integrator correctly |
| `ReactionNetwork.FirstOrderDecayMatchesItsClosedForm`, `ReactionNetwork.ARateLawMayDependOnAnotherSpecies` (`tests/test_reactionnetwork.cpp`) | Through the network's local system |
| `ReactionNetworkSolver.DecayThroughTheFullSolverMatchesItsClosedForm` | In a basin at rest, decay through the split step matches \f$e^{-kt}\f$ to 10⁻⁶ and the reaction phase is actually reached |
| `ReactionNetworkSolver.LinearDecayInAStirredBasinFollowsTheBulkLaw` | Under a gravity current the total mass of a linearly decaying dye follows \f$M_0 e^{-kt}\f$ to 10⁻⁵ relative, so the split neither drops nor double-counts a step |
| `ReactionNetwork.AZeroOrderSinkGoesNegativeAndSaysSo` | A sink driven negative is reported in the diagnostics |
| Writer D checks `checks/stiff-reaction` and `checks/nan-rate` (artifacts of this edition) | The silent failure and the NaN propagation of Section 8.6 |

## 8.11 Source map

| Step | File | Function |
| --- | --- | --- |
| Integrator, stages, controller | `src/kinetics/odesolver.cpp` | `Kinetics::integrate` (with the file-local `rkqs` and `rkck`) |
| Constants | `include/fvqual/kinetics/odesolver.h` | `MAXSTP`, `TINY`, `SAFETY`, `PGROW`, `PSHRNK`, `ERRCON` |
| Local system per cell, diagnostics, tolerance | `src/kinetics/reactionnetwork.cpp` | `ReactionNetwork::integrate` |
| Place in the step | `src/hydro/internalmode.cpp` | `InternalModeSolver::step` |
