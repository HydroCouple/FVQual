@page fvq_hydro_ref_ch7_vertical_mixing Chapter 7: Turbulence and Vertical Mixing

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

Vertical mixing decides whether a thermocline survives a windy week. FVQual computes an eddy
viscosity \f$\nu\f$ for momentum and an eddy diffusivity \f$K\f$ for scalars at every interior layer
interface, once per internal step, and applies both through implicit tridiagonal solves, so thin
layers impose no diffusive time-step limit. This chapter documents the two closures — a
Richardson-number damping by default and an optional two-equation \f$k\f$–\f$\varepsilon\f$ model —
the implicit exchange operators that consume them, and the templated column physics that the
derivative-carrying thermal column shares with the solver.

## 7.1 Scope

`InternalModeSolver::updateVerticalMixing(dt)` runs at stage 8 of the step (§1.4), after the density
update and before the pressure gradient, from the velocities and densities at the start of the
step. Its coefficients are used twice in the same step: by the momentum solve (stage 15, on the old
cell volumes) and by the scalar diffusion (stage 20, on the new volumes). The surface and bed
interfaces carry no eddy exchange; the wind stress and the bed drag act there instead
(Chapter 5), and scalars have no diffusive flux through the surface or the bed (the surface heat flux
is applied separately, in the @ref fvq_quality_reference_manual "Water Quality Reference Manual").

## 7.2 Interface gradients {#fvq_hydro_ch7_gradients}

At interior interface \f$k\f$ of column \f$i\f$, between layer \f$k - 1\f$ above and layer \f$k\f$
below, with the centre spacing \f$\bar{\Delta z}_k = (\Delta z_{k-1} + \Delta z_k)/2\f$:

| | | | |
|---|---|---|---|
| \f[N^2_k = \frac{g}{\rho_0}\, \frac{\rho_k - \rho_{k-1}}{\bar{\Delta z}_k}\f] | Squared buoyancy frequency (s⁻², positive when stable) | (7-1) | |
| \f[S^2_k = \frac{(u_{k-1} - u_k)^2 + (v_{k-1} - v_k)^2}{\bar{\Delta z}_k^{\,2}}\f] | Squared shear (s⁻²) | (7-2) | |

\f$g\f$ is gravity (m/s²) and \f$\rho_0\f$ the reference density (kg/m³). The gradient Richardson
number is

| | | | |
|---|---|---|---|
| \f[Ri_k = \frac{N^2_k}{\max(S^2_k,\ 10^{-12})}\f] | Gradient Richardson number | (7-3) | |

the floor \f$10^{-12}\f$ s⁻² keeping \f$Ri\f$ finite in shear-free water.

## 7.3 Richardson-number closure (default) {#fvq_hydro_ch7_richardson}

Unless `InternalModeOptions::useTurbulenceClosure` is set, every interior interface takes, in this
order:

1. If \f$\bar{\Delta z}_k \le 0\f$: \f$\nu = s_\nu \nu_b\f$, \f$K = s_K K_b\f$.
2. If \f$N^2_k < 0\f$ (statically unstable): **convective adjustment**, \f$\nu = K = K_c\f$.
3. Otherwise the form of Pacanowski and Philander (1981), with their \f$\alpha = 5\f$ and \f$n = 2\f$:

| | | | |
|---|---|---|---|
| \f[D = 1 + 5\, Ri, \qquad \nu' = \frac{\nu_0}{D^2} + \nu_b\f] | Damping factor and unscaled viscosity | (7-4) | |
| \f[\nu = s_\nu\, \nu', \qquad K = s_K \left( \frac{\nu'}{D} + K_b \right)\f] | Viscosity and diffusivity (m²/s) | (7-5) | |

| Symbol | Meaning | Default | Key |
|---|---|---|---|
| \f$\nu_0\f$ | neutral eddy viscosity | \f$10^{-2}\f$ m²/s | `neutralViscosity` |
| \f$\nu_b\f$ | background viscosity | \f$10^{-6}\f$ m²/s | `backgroundViscosity` |
| \f$K_b\f$ | background diffusivity | \f$10^{-7}\f$ m²/s | `backgroundDiffusivity` |
| \f$K_c\f$ | convective mixing | 0.1 m²/s | `convectiveMixing` |
| \f$s_\nu, s_K\f$ | stable-mixing multipliers | 1, 1 | `stableViscosityScale`, `stableDiffusivityScale` (native only) |

*Table 7-1 Richardson-closure coefficients (`InternalModeOptions`; all but the multipliers are also
`FVQ_Options` fields of the C API and composition keys, @ref fvq_engine_arg_hydrodynamics "Engine §2.2.25").*

Mixing falls as the square of \f$1 + 5Ri\f$ for momentum and the cube for scalars, so a strong
thermocline (\f$Ri \gg 1\f$) is left with nearly the background values — which is why the background
diffusivity is small: a generous floor erodes the thermocline. \f$N^2 = 0\f$ exactly (neutral) gives
\f$\nu = \nu_0 + \nu_b\f$. The scalar diffusivity is built from the **unscaled** viscosity
\f$\nu'\f$, so \f$s_\nu\f$ and \f$s_K\f$ act independently on their own coefficients. Neither
multiplier touches the convective branch: a statically unstable column is mixed at \f$K_c\f$ whatever
the multipliers. The multipliers exist for diagnostic experiments (for example the `fvqual-degray` driver's
`scalar_nomix` and `viscosity_nomix` runs); they must be finite and non-negative and require the
Richardson closure ("stable mixing scales must be finite and nonnegative, and require Richardson
mixing").

**Example.** With the defaults, an interface with \f$N^2 = 1.47\times10^{-3}\f$ s⁻² (the
20 °C/10 °C thermocline of Chapter 6) and a shear of 0.01 m/s per metre (\f$S^2 = 10^{-4}\f$ s⁻²)
has \f$Ri = 14.7\f$, \f$D = 74.5\f$, \f$\nu' = 10^{-2}/74.5^2 + 10^{-6} = 2.80\times10^{-6}\f$ m²/s
and \f$K = 2.80\times10^{-6}/74.5 + 10^{-7} = 1.38\times10^{-7}\f$ m²/s: within 40% of the background
diffusivity.

The largest \f$Ri\f$ over stable interfaces is reported as `InternalModeDiagnostics::maxRichardson`.
The form is diagnostic: mixing is a function of the gradients at this moment, so a wind-stirred
layer cannot persist into calm and turbulence cannot be carried away from where it was produced.

## 7.4 Two-equation k–ε closure {#fvq_mixing}

With `useTurbulenceClosure = true` (native `InternalModeOptions`; the `kepsilon` argument of the
`fvqual-degray` driver, `apps/degray/main.cpp`; no composition or C API key), `TurbulenceClosure::advanceColumn` replaces the
Richardson coefficients. It carries the turbulent kinetic energy \f$k\f$ (m²/s²) and its dissipation
rate \f$\varepsilon\f$ (m²/s³) at the \f$K + 1\f$ interfaces of every column, so turbulence has a
memory. The continuous model is the standard \f$k\f$–\f$\varepsilon\f$ closure (Launder and Spalding,
1974), the member of the generic length-scale family (Umlauf and Burchard, 2003) at
\f$p = 3, m = 1.5, n = -1\f$:

| | | | |
|---|---|---|---|
| \f[\frac{\partial k}{\partial t} = \frac{\partial}{\partial z}\left( \frac{\nu_t}{\sigma_k} \frac{\partial k}{\partial z} \right) + P + B - \varepsilon\f] | TKE | (7-6) | |
| \f[\frac{\partial \varepsilon}{\partial t} = \frac{\partial}{\partial z}\left( \frac{\nu_t}{\sigma_\varepsilon} \frac{\partial \varepsilon}{\partial z} \right) + \frac{\varepsilon}{k}\left( c_1 P + c_3 B - c_2 \varepsilon \right)\f] | Dissipation | (7-7) | |
| \f[P = \nu_t S^2, \qquad B = -K_t N^2\f] | Shear and buoyancy production | (7-8) | |

**Stability functions and coefficients.** The eddy coefficients use quasi-equilibrium stability
functions of the dimensionless stratification \f$\alpha_N = N^2 k^2 / \varepsilon^2\f$, clamped to
the fitted range \f$[-0.28, 0.56]\f$ because the rational forms have a pole outside it (Galperin et
al., 1988, as coded):

| | | | |
|---|---|---|---|
| \f[S_M = \frac{0.0906}{1 + 1.732\, \alpha_N}, \qquad S_H = \frac{0.1243}{1 + 2.681\, \alpha_N}\f] | Momentum and scalar stability functions | (7-9) | |
| \f[\nu_t = \mathrm{clamp}\left( \sqrt{2}\, S_M \frac{k^2}{\varepsilon},\ \nu_{\min},\ \nu_{\max} \right), \qquad K_t = \mathrm{clamp}\left( \sqrt{2}\, S_H \frac{k^2}{\varepsilon},\ K_{\min},\ \nu_{\max} \right)\f] | Eddy viscosity and diffusivity | (7-10) | |

The \f$\sqrt{2}\f$ converts between the \f$q^2 = 2k\f$ convention of the fit and \f$k\f$. At
\f$\alpha_N = 0\f$ the effective coefficient is \f$\sqrt{2} \times 0.0906 = 0.128\f$, not the
\f$c_\mu = 0.09\f$ of the standard model; \f$c_\mu\f$ enters only the wall conditions below. The
turbulent Prandtl number \f$S_M / S_H\f$ rises from 0.35 at the unstable bound through 0.73 at
neutral to 0.93 at the stable bound.

| Symbol | Meaning | Default (`TurbulenceOptions`) |
|---|---|---|
| \f$c_\mu\f$ | wall-equilibrium coefficient | 0.09 (`cMu`) |
| \f$c_1, c_2\f$ | production and destruction of \f$\varepsilon\f$ | 1.44, 1.92 |
| \f$c_3\f$ | buoyancy in \f$\varepsilon\f$: stable, unstable | −0.4 (`c3Stable`), 1.0 (`c3Unstable`) |
| \f$\sigma_k, \sigma_\varepsilon\f$ | Schmidt numbers | 1.0, 1.3 |
| \f$\kappa\f$ | von Kármán constant | 0.41 |
| \f$k_{\min}, \varepsilon_{\min}\f$ | floors | \f$10^{-8}\f$ m²/s², \f$10^{-12}\f$ m²/s³ |
| \f$\nu_{\min}, K_{\min}\f$ | floors (molecular) | \f$10^{-6}\f$, \f$10^{-7}\f$ m²/s |
| \f$\nu_{\max}\f$ | ceiling of both coefficients | 0.1 m²/s |
| \f$z_{0b}, z_{0s}\f$ | bed and surface roughness lengths | 0.005 m, 0.02 m |

*Table 7-2 \f$k\f$–\f$\varepsilon\f$ coefficients. `InternalModeSolver` does not expose its closure
object, so these defaults cannot be changed through the solver.*

**Discretization, per column and step.** The interfaces \f$m = 0, \dots, K\f$ (surface to bed) have
spacings \f$h_m = \Delta z_0\f$ at \f$m = 0\f$, \f$\Delta z_{K-1}\f$ at \f$m = K\f$, and
\f$(\Delta z_{m-1} + \Delta z_m)/2\f$ between; \f$N^2\f$ and \f$S^2\f$ are (7-1) and (7-2) at interior
interfaces and zero at the surface and bed. With \f$k^n, \varepsilon^n\f$ from the previous step
(floored):

1. Evaluate \f$\nu_t, K_t\f$ by (7-9) and (7-10) from \f$k^n, \varepsilon^n\f$ — production is
   explicit.
2. Solve for \f$k^{n+1}\f$, implicit in diffusion and in the sink:
   \f[ \left( 1 + \lambda^-_m + \lambda^+_m + \Delta t\, \frac{\varepsilon^n_m}{k^n_m} \right) k_m^{n+1} - \lambda^-_m k_{m-1}^{n+1} - \lambda^+_m k_{m+1}^{n+1} = k^n_m + \Delta t \left( \nu_{t,m} S^2_m - K_{t,m} N^2_m \right), \qquad \lambda^{\pm}_m = \frac{\Delta t\, (\nu_{t,m} + \nu_{t,m\pm1})/2}{\sigma_k\, h_m\, h_{m\pm1}}, \f]
   with Dirichlet rows at the walls, then floor at \f$k_{\min}\f$. The sink on the diagonal cannot
   drive \f$k\f$ negative however large the step.
3. Solve for \f$\varepsilon^{n+1}\f$ the same way with \f$\sigma_\varepsilon\f$, diagonal sink
   \f$\Delta t\, c_2 \varepsilon^n / k\f$ and source
   \f$\Delta t (\varepsilon^n/k)(c_1 P + c_3 B)\f$, where \f$k\f$ is the new \f$k^{n+1}\f$ and
   \f$c_3 = c_{3,\mathrm{stable}}\f$ when \f$N^2 \ge 0\f$, \f$c_{3,\mathrm{unstable}}\f$ otherwise; floor at
   \f$\varepsilon_{\min}\f$.
4. Recompute \f$\nu_t, K_t\f$ by (7-9) and (7-10) from the new state and write them to the
   interfaces.

**Wall conditions.** With the surface friction velocity
\f$u_{*s} = \sqrt{\Vert \vec{\tau}_s \Vert / \rho_0}\f$ from this step's wind stress and the bed friction
velocity \f$u_{*b} = \sqrt{C_b}\, \Vert \mathbf{u}_b \Vert\f$ from the internal bed drag (5-12), so
the two schemes agree on how rough the bed is:

| | | | |
|---|---|---|---|
| \f[k_{\mathrm{wall}} = \max\left( \frac{u_*^2}{\sqrt{c_\mu}},\ k_{\min} \right), \qquad \varepsilon_{\mathrm{wall}} = \max\left( \frac{u_*^3}{\kappa\, (z_0 + \Delta z_{\mathrm{wall}}/2)},\ \varepsilon_{\min} \right)\f] | Constant-stress-layer wall values | (7-11) | |

\f$\Delta z_{\mathrm{wall}}\f$ is the thickness of the layer next to the wall. Evaluating
\f$\varepsilon\f$ at \f$z_0 + \Delta z/2\f$, the distance the wall node represents, instead of at
\f$z_0\f$ alone matters: the source records that at \f$z_0 = 0.02\f$ m the latter is 25 times too large and produced a dip in
\f$k\f$ one interface from the wall.

**Initialization.** \f$k\f$ and \f$\varepsilon\f$ start at their floors. During `initialize` the
coefficients come from the Richardson closure (the call has no step to advance over); the
\f$k\f$–\f$\varepsilon\f$ closure takes over at the first step. `maxRichardson` is reported as zero
while the closure is active.

Measured against DeGray Lake casts to day 150 at 30 layers, the closure improves on Richardson
damping in every band below 10 m and by about 5% overall (3.42 °C against 3.59 °C RMSE, both with
wind stress); both over-mix the interior. This comparison is documented in the closure's source; the
seasonal validation is in @ref fvq_application_ch4_degray.

## 7.5 Implicit vertical exchange {#fvq_hydro_ch7_implicit_exchange}

Both the momentum and the scalars are exchanged vertically by backward Euler with a conductance
between adjacent cells. For cells \f$k-1\f$ and \f$k\f$ sharing interface \f$k\f$ of area
\f$A^I_k\f$ (m²) and coefficient \f$\kappa_k\f$ (\f$\nu\f$ or \f$K\f$, m²/s):

| | | | |
|---|---|---|---|
| \f[G_k = \frac{\kappa_k A^I_k}{\max(\bar{\Delta z}_k,\ 10^{-12})}\f] | Conductance (m³/s) | (7-12) | |
| \f[\left( 1 + \frac{\Delta t\, G_k}{V_k} + \frac{\Delta t\, G_{k+1}}{V_k} \right) \phi_k^{n+1} - \frac{\Delta t\, G_k}{V_k} \phi_{k-1}^{n+1} - \frac{\Delta t\, G_{k+1}}{V_k} \phi_{k+1}^{n+1} = \phi^*_k\f] | Row of the column system | (7-13) | |

with \f$G_0 = G_K = 0\f$. Each row is diagonally dominant, the system is solved by the Thomas
algorithm in \f$O(K)\f$ with no pivoting, and each thread assembles its own system in its own
workspace. Because the exchange between two cells is \f$\Delta t\, G_k (\phi_{k-1} - \phi_k)\f$ in
both rows, with each row divided by its own volume, \f$\sum_k V_k \phi_k\f$ is conserved exactly
even when the volumes differ, and a uniform \f$\phi\f$ is a solution. There is no diffusive stability
limit.

- **Momentum** (stage 15) uses \f$\kappa = \nu\f$, the interface areas and the **old** volumes, and adds
  the wind and bed-drag terms of (5-10).
- **Scalars** (stage 20) use \f$\kappa = K\f$ and the **new** volumes. In a column without a storage
  curve the code writes the coefficient as \f$\Delta t K_k / (\max(\Delta z_k, 10^{-12})\, \bar{\Delta z}_k)\f$,
  which equals \f$\Delta t\, G_k / V_k\f$ when \f$A^I = A\f$ and \f$V = A \Delta z\f$; with a storage curve
  it uses (7-12) and (7-13) directly.

**Example (two cells).** A tapered column with \f$V_0 = 160\f$ m³, \f$V_1 = 80\f$ m³, contact area
60 m², spacing 2 m and \f$\nu = 0.1\f$ m²/s has \f$G = 3\f$ m³/s. Over \f$\Delta t = 10\f$ s the velocity
difference decays by \f$1/[1 + 10 \times 3 \times (1/160 + 1/80)] = 0.64\f$, from 2 to 1.28 m/s, and
the mass-weighted momentum is unchanged. The same column without a taper (200 m³ each, 100 m²) has
\f$G = 5\f$ m³/s and decays by \f$1/1.5\f$, to 4/3 m/s.

## 7.6 Differentiable column physics {#fvq_hydro_ch7_differentiable}

The density polynomial, the Richardson closure, the exchange coefficient, the wind-stress law and the
surface heat terms are written once, as function templates in `Hydro::ColumnPhysics`
(`freshwaterDensity`, `richardson`, `exchange`, `wind`, `surface`). The production solver
instantiates them with `double`. The derivative-carrying thermal column, `ThermalColumnTrace`,
instantiates them with `Differentiation::Scalar`, the value-and-tape type of
[differential.hpp](../../../../../src/hydro/differential.hpp), so its derivatives are derivatives of the
same arithmetic the solver executes.

**The local tape.** A `Scalar` holds a value, a tape pointer and a node index. Each arithmetic
operation (+, −, ×, ÷, `exp`, `log`, `pow`, `sin`, `cos`, `abs`) appends a node with at most two
parents and their local partial derivatives. `Tape::jvp(direction, outputs)` sweeps forward to give
Jacobian–vector products; `Tape::vjp(outputs, cotangents)` sweeps backward to give
vector–Jacobian products. A tape lives for one operator applied to one column step. It refuses mixed
tapes, non-finite local derivatives and variable exponents of non-positive bases ("mixed local
differentiation tapes", "nonfinite local derivative", "variable exponent requires a positive base for
differentiation"). Branches are taken on values: a floor such as \f$\max(S^2, 10^{-12})\f$ or the
temperature clamp of (6-1) has zero derivative on its flat side, and `abs` at zero takes the positive
branch.

**What the thermal column differentiates, hydrodynamically.** One closed, always-wet column with a
linear storage taper, Richardson mixing, wind shear and the meteorological heat budget; zero bed
friction, zero Coriolis, upwind transport, no horizontal mixing, no sources. Its state is temperature
and the two velocity components' departures from their thickness-weighted means; its parameters
include wind speed and direction, the drag coefficient, \f$\nu_0\f$, \f$\nu_b\f$, \f$K_b\f$, the
two stable-mixing multipliers and depth and area scales, as well as the heat-budget coefficients. On
construction it runs the native `InternalModeSolver` and requires the templated step to reproduce it
to \f$2\times10^{-10}\f$ ("native thermal-column forward qualification failed"); it refuses derivatives
near a branch — \f$\vert N^2 \vert < 10^{-11}\f$, shear at the \f$10^{-12}\f$ floor, a temperature at the
clamp, full cloud cover, or zero wind with a linear wind function — and stores checkpoints every
\f$\lceil\sqrt{n}\rceil\f$ of its \f$n\f$ steps so the reverse sweep recomputes blocks instead of
storing the whole trajectory. The thermal column's heat terms, outputs and C API are documented in
the @ref fvq_quality_reference_manual "Water Quality Reference Manual"; its use is described in
@ref fvq_engine_ch5_derivatives "Engine Manual §5".

## 7.7 Inputs

Table 7-1 lists the Richardson coefficients, all reachable through `FVQ_Options` and, as
`neutral_viscosity_m2_s`, `background_viscosity_m2_s`, `background_diffusivity_m2_s` and
`convective_mixing_m2_s`, through a composition, except the two multipliers; Table 7-2 lists the
\f$k\f$–\f$\varepsilon\f$ coefficients, reachable by no public path. The closure switch is set from a composition by
`vertical_mixing_closure` (`k-epsilon`); the C API does not reach it.
The wind stress that drives the surface friction velocity comes from the meteorology section or from
`windStressX/Y` (Chapter 11); the bed roughness from `manningN` or the mesh package `roughness`.

## 7.8 Assumptions and limitations

- The Richardson closure is local in time and space: no memory, no transport of turbulence.
- Both closures over-mixed the DeGray hypolimnion by 3 to 4 °C under wind stress.
- The \f$k\f$–\f$\varepsilon\f$ discretization uses interface spacings \f$h_m h_{m\pm1}\f$ in its
  diffusion coefficients, which is not a conservative finite-volume form on unequal layers; the
  closure's own variables are not required to be conserved.
- The \f$k\f$–\f$\varepsilon\f$ closure is not reachable from the C API. One test runs it inside the
  full internal mode (§7.9), for boundedness and conservation; no test compares its profiles with
  measurements or a reference model.
- Both closures use the same coefficients in every column; there is no horizontal variation of the
  background values.

## 7.9 Verification

| Test | What it shows |
|---|---|
| `InternalMode.StratificationSuppressesVerticalMixing` | Interior mixing in a stratified basin is below a homogeneous control, and \f$Ri > 1\f$ |
| `InternalMode.TheKEpsilonClosureRunsInTheFullModel` | The two-equation closure in the full internal mode: a wind-stirred (0.1 Pa), stratified basin over 600 s keeps every coefficient finite and within the closure's bounds, mixes at the surface (about 3×10⁻³ m²/s) while the thermocline stays at the floor, and conserves heat to 10⁻¹⁰ |
| `MomentumGeometry.StableScalarAndViscosityScalesAreIndependent` | \f$s_\nu\f$ and \f$s_K\f$ act only on their own coefficient; convective adjustment survives both |
| `MomentumGeometry.InvalidAndUnsupportedDiagnosticScalesAreRefused` | Negative or infinite multipliers, and multipliers with the two-equation closure, are refused |
| `MomentumGeometry.TaperedViscosityMatchesIndependentTwoBoxImpulse` | The two-cell example of §7.5 to \f$10^{-12}\f$, with the audit's dissipation and residuals |
| `MomentumGeometry.PrismaticViscosityRetainsTheAnalyticLimit` | The prismatic limit, 4/3 m/s |
| `Hypsography.VerticalDiffusionUsesInterfaceAreaAndUnequalCellVolumes` | The scalar form of (7-13) against the same two-box oracle |
| `Turbulence.StabilityFallsAsStratificationStrengthens`, `Turbulence.TheTurbulentPrandtlNumberRisesWithStratification`, `Turbulence.StabilityIsBoundedOutsideItsFittedRange` | (7-9) and its clamps |
| `Turbulence.AConstantStressLayerReachesTheLogLayerEnergy` | Near the wall \f$k\f$ lies within a factor of two of \f$u_*^2/\sqrt{c_\mu}\f$ and falls toward mid-channel |
| `Turbulence.StrongerFrictionMakesMoreTurbulence` | Surface energy quadratic in \f$u_*\f$ (ratio 4 ± 0.2) |
| `Turbulence.TurbulenceDecaysWhenNothingDrivesIt`, `Turbulence.StillWaterStaysFiniteAndAtItsFloor` | Decay to the floors without forcing |
| `Turbulence.StratificationSuppressesMixingAtTheInterface`, `Turbulence.AnUnstableColumnMixesHarderThanANeutralOne` | Buoyancy effects in both directions |
| `Turbulence.ALargeStepDoesNotDriveEnergyNegative` | The implicit sink keeps \f$k\f$ positive |
| `ThermalColumn.*` (4 tests) | Directional derivatives of the column physics against differences, checkpoint policies, and refusal at a branch (Water Quality Reference Manual) |

## 7.10 Source map

| Step | File | Function |
|---|---|---|
| Interface gradients and both closures | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::updateVerticalMixing` |
| Richardson form, exchange coefficient | [columnphysics.h](../../../../../include/fvqual/hydro/columnphysics.h) | `ColumnPhysics::richardson`, `ColumnPhysics::exchange` |
| \f$k\f$–\f$\varepsilon\f$ | [turbulence.cpp](../../../../../src/hydro/turbulence.cpp) | `TurbulenceClosure::advanceColumn`, `stabilityMomentum`, `stabilityScalar` |
| Momentum vertical solve | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::advanceMomentum`, `solveTridiagonal` |
| Scalar vertical solve | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::transportScalars` |
| Local tape | [differential.hpp](../../../../../src/hydro/differential.hpp) | `Differentiation::Tape::jvp`, `Tape::vjp` |
| Thermal column | [thermalcolumn.cpp](../../../../../src/hydro/thermalcolumn.cpp) | `ThermalColumnTrace` |
| Options | [turbulence.h](../../../../../include/fvqual/hydro/turbulence.h) | @ref FVQual::Hydro::TurbulenceOptions |
