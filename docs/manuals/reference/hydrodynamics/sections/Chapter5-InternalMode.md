@page fvq_hydro_ref_ch5_internal_mode Chapter 5: Internal Mode and Baroclinic Pressure

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

The internal mode, @ref FVQual::Hydro::InternalModeSolver, advances the three-dimensional velocity,
the layer geometry and the transported scalars once per internal step, and drives the external mode
as a subcycled inner loop. This chapter documents the hydrodynamic half of that step: the
baroclinic pressure gradient, the internal momentum equation, the reconciliation of the two modes,
the diagnosis of the vertical flux, and the internal time step. The order of the whole step is in
@ref fvq_hydro_ch1_step_order "§1.4".

## 5.1 Scope

The internal mode is hydrostatic: pressure is the weight of the water above, and vertical momentum
is diagnostic. That covers stratification, wind setup and mixing, plunging inflows, selective
withdrawal and basin-scale internal seiches. It does not cover flows in which vertical and
horizontal scales converge: nonlinear internal solitons, Kelvin–Helmholtz billows, aeration
plumes. Every pressure term reaches the momentum equation through the `IPressureClosure` interface,
so that a non-hydrostatic correction could be added without changing the momentum assembly; only the
hydrostatic closure exists.

## 5.2 The baroclinic pressure gradient {#fvq_hydro_ch5_pressure}

`HydrostaticPressureClosure::baroclinicAcceleration` evaluates the second term of (2-7),
\f$-(g/\rho_0)\nabla_h \mathcal{P}\f$, in every cell, from the density field and the layer geometry
at the start of the step.

**Column integrals.** For each column the anomaly integral is accumulated down from the surface at
the interfaces:

| | | | |
|---|---|---|---|
| \f[\mathcal{P}_{i,0} = 0, \qquad \mathcal{P}_{i,k+1} = \mathcal{P}_{i,k} + (\rho_{i,k} - \rho_0)\, \Delta z_{i,k}\f] | Anomaly integral at interface \f$k\f$ (kg/m²) | (5-1) | |

**In-layer density.** Within layer \f$k\f$, density is reconstructed as
\f$\rho(z) = \rho_k + \gamma_k (z - z_{c,k})\f$, with \f$z_{c,k} = (z_k + z_{k+1})/2\f$ the layer
centre. The slope \f$\gamma_k\f$ (kg/m⁴) is

| | | | |
|---|---|---|---|
| \f[\gamma_k = \mathrm{minmod}\left( \frac{\rho_{k-1} - \rho_k}{z_{c,k-1} - z_{c,k}},\ \frac{\rho_k - \rho_{k+1}}{z_{c,k} - z_{c,k+1}} \right), \qquad 0 < k < K - 1\f] | Limited interior slope | (5-2) | |

where minmod returns the argument of smaller magnitude when both have the same sign and zero
otherwise, so the reconstruction never creates an extremum across a sharp thermocline. The top and
bottom layers take the unlimited one-sided slopes to their single neighbor,
\f$(\rho_0 - \rho_1)/(z_{c,0} - z_{c,1})\f$ and \f$(\rho_{K-1} - \rho_{K-2})/(z_{c,K-1} - z_{c,K-2})\f$;
setting them to zero would give different surface and bed integrals in columns with different layer
spacing even in resting water. A one-layer column, and the piecewise-constant option
(`HydrostaticPressureClosure::Options::linearDensityReconstruction = false`), use
\f$\gamma = 0\f$. Linear reconstruction is the default and is not reachable from a composition.

**Integral at an arbitrary elevation.** For \f$z\f$ inside layer \f$k\f$ of column \f$i\f$:

| | | | |
|---|---|---|---|
| \f[\mathcal{P}_i(z) = \mathcal{P}_{i,k} + (\rho_k - \rho_0)(z_k - z) + \frac{\gamma_k}{2}\left[ (z_k - z_{c,k})^2 - (z - z_{c,k})^2 \right]\f] | Exact integral of the reconstruction | (5-3) | |

\f$\mathcal{P}_i(z) = 0\f$ above the surface, and below the bed the deepest anomaly is extended:
\f$\mathcal{P}_{i,K} + (\rho_{K-1} - \rho_0)(b_i - z)\f$.

**Shared elevation and Green–Gauss.** For cell \f$(i, k)\f$ every edge is evaluated at the cell's own
centre elevation \f$z = z_{c,i,k}\f$, and each neighbor integrates its own profile down to that same
physical elevation, not along its sloping layer:

| | | | |
|---|---|---|---|
| \f[\mathcal{P}_e = \left\{ \begin{array}{ll} \mathcal{P}_i(z) & e \mathrm{\ is\ a\ boundary\ edge,\ or\ } z \le b_j \\ \frac{1}{2}\left[ \mathcal{P}_i(z) + \mathcal{P}_j(z) \right] & \mathrm{otherwise} \end{array} \right.\f] | Edge value, \f$j\f$ the neighbor | (5-4) | |
| \f[\mathbf{a}_{bc,i,k} = -\frac{g}{\rho_0}\, \frac{1}{A_i}\sum_{e \in i} \chi_{i,e}\, L_e\, \mathcal{P}_e\, \mathbf{n}_e\f] | Baroclinic acceleration (m/s²) | (5-5) | |

Because \f$\sum_e \chi_{i,e} L_e \mathbf{n}_e = 0\f$, the cell's own term cancels, and (5-5) equals
\f$-(g/2\rho_0 A_i) \sum_e \chi_{i,e} L_e [\mathcal{P}_j(z) - \mathcal{P}_i(z)]\, \mathbf{n}_e\f$ over the
interior edges whose neighbor's bed lies below \f$z\f$. Three consequences follow:

- A horizontally uniform density profile gives identical \f$\mathcal{P}\f$ at a shared elevation, so
  the acceleration is exactly zero on a flat bed, whatever the layering. Any function of elevation
  alone cancels the same way, which is why subtracting a horizontally uniform reference profile has
  no effect here (the source records that it changed nothing measurable and was removed). Subtracting the constant
  \f$\rho_0\f$ is different and mandatory (Chapter 2).
- Over a sloping bed the cancellation is no longer exact, because the two columns represent the same
  profile on layers at different elevations; the residual comes only from the discrete profile and
  converges under vertical refinement.
- Below a neighbor's bed the edge is treated as a solid sidewall. Extrapolating the neighbor's water
  below its bed would add a fictitious pressure contrast across a depth step.

**Coupling to the external mode.** The external mode receives the thickness-weighted column mean

| | | | |
|---|---|---|---|
| \f[\bar{\mathbf{a}}_{bc,i} = \frac{\sum_k \Delta z_{i,k}\, \mathbf{a}_{bc,i,k}}{\sum_k \Delta z_{i,k}}\f] | Depth-mean baroclinic acceleration | (5-6) | |

as a body acceleration (4-13), fixed for the step. Without it the surface would stay flat while the
interior accelerated, and the mode adjustment (§5.4) would remove the barotropic response instead of
reconciling it: a lock exchange would not propagate.

## 5.3 Internal momentum {#fvq_hydro_ch5_momentum}

`InternalModeSolver::advanceMomentum` runs after the external subcycle and before the geometry is
updated, so it uses the cell volumes \f$V^n\f$ and thicknesses of the start of the step, and the
layer fluxes \f$q_{e,k}\f$ and vertical fluxes \f$\omega\f$ of the **previous** step. It has an
explicit predictor and an implicit vertical correction.

**Explicit predictor.** For each cell with \f$V_{i,k} > 0\f$, with
\f$F^{\mathrm{out}}_{e,k} = \chi_{i,e}\, q_{e,k}\f$ the layer volume flux leaving the cell through
interior edge \f$e\f$ (m³/s) and \f$j\f$ the neighbor:

| | | | |
|---|---|---|---|
| \f[\mathcal{A}^h_{i,k} = \sum_{e \in i,\ F^{\mathrm{out}}_{e,k} < 0} \left( -F^{\mathrm{out}}_{e,k} \right) (u_{j,k} - u_{i,k})\f] | Horizontal advection, upwind, advective form | (5-7) | |
| \f[\mathcal{A}^v_{i,k} = \left[ -\omega_{i,k} A_i \right]^{+} (u_{i,k-1} - u_{i,k}) + \left[ \omega_{i,k+1} A_i \right]^{+} (u_{i,k+1} - u_{i,k})\f] | Vertical advection (\f$[x]^+ = \max(x, 0)\f$; terms dropped at the surface and bed) | (5-8) | |
| \f[u^{*}_{i,k} = u^n_{i,k} + \Delta t \left[ R_u + \tfrac{f}{2} \left( v^n_{i,k} + v^{*}_{i,k} \right) \right], \quad v^{*}_{i,k} = v^n_{i,k} + \Delta t \left[ R_v - \tfrac{f}{2} \left( u^n_{i,k} + u^{*}_{i,k} \right) \right], \quad R_u = \frac{\mathcal{A}^h + \mathcal{A}^v}{V_{i,k}} + a_{bc,x}\f] | Predictor | (5-9) | |

with \f$\mathcal{A}\f$ of (5-7) and (5-8) and the same for \f$v\f$ in \f$R_v\f$. Only inflow through a face changes the cell's velocity, toward the velocity
of the water arriving, so a uniform velocity field is unchanged by advection regardless of the
divergence of the breathing layers. Horizontal viscosity (zero by default) then acts on
\f$u^*\f$ and \f$v^*\f$ as a substepped operator of its own,
@ref fvq_hydro_ref_ch8_horizontal_diffusion "Chapter 8" (8-7). \f$f\f$ is the Coriolis
parameter (`coriolis`, default 0 1/s; set \f$2\Omega\sin\phi\f$ for a large lake). The Coriolis term
is trapezoidal with the other rates held, and (5-9) is solved in closed form: with
\f$\alpha = \tfrac{1}{2} f\Delta t\f$,
\f$u^* = [(1-\alpha^2)u^n + 2\alpha v^n + \Delta t(R_u + \alpha R_v)]/(1+\alpha^2)\f$ and
\f$v^* = [(1-\alpha^2)v^n - 2\alpha u^n + \Delta t(R_v - \alpha R_u)]/(1+\alpha^2)\f$. An inertial
oscillation keeps its amplitude, where forward Euler would grow it by \f$\sqrt{1 + (f\Delta t)^2}\f$
a step (10% per inertial period at 45° N with 300 s steps). The external mode rotates the depth mean
by the same rule (4-14), and the depth mean of the internal term is the term of the depth mean, so
the mode adjustment removes no rotation. With \f$f = 0\f$ the predictor is the explicit
\f$u^* = u^n + \Delta t R_u\f$.

**Implicit vertical viscosity, wind and bed drag.** Each column then solves one tridiagonal system
per velocity component, backward Euler in the vertical exchange:

| | | | |
|---|---|---|---|
| \f[\left( 1 + \beta_{k}^{-} + \beta_{k}^{+} + \delta_{k,K-1}\, \Delta t\, \frac{C_b \Vert \mathbf{u}^*_b \Vert A^{I}_{i,K}}{V_{i,K-1}} \right) u^{n+1}_{k} - \beta_k^{-} u^{n+1}_{k-1} - \beta_k^{+} u^{n+1}_{k+1} = u^*_k + \delta_{k,0}\, \Delta t\, \frac{\tau_{s,x} A^{I}_{i,0}}{\rho_0 V_{i,0}}\f] | Vertical momentum solve | (5-10) | |
| \f[\beta_k^{-} = \frac{\Delta t\, \nu_{i,k} A^{I}_{i,k}}{V_{i,k}\, \bar{\Delta z}_{k}}, \qquad \beta_k^{+} = \frac{\Delta t\, \nu_{i,k+1} A^{I}_{i,k+1}}{V_{i,k}\, \bar{\Delta z}_{k+1}}, \qquad \bar{\Delta z}_{k} = \frac{\Delta z_{k-1} + \Delta z_{k}}{2}\f] | Exchange coefficients | (5-11) | |
| \f[C_b = \frac{g\, n_{M,i}^2}{h_{f,i}^{1/3}}\f] | Bed drag coefficient (dimensionless) | (5-12) | |

\f$h_{f,i}\f$ is the friction depth of the external mode (4-15): the column depth \f$H_i\f$ for a
prism, or with a storage curve the conveyance depth \f$h_{c,i}\f$ of Chapter 9 when it exceeds the dry
depth, both at the start-of-step surface. The column depth is the deepest point, which almost none of
a natural section reaches, so using it set the drag low by \f$(h_c/H)^{1/3}\f$: 0.85 on the tapered
test column, about 0.73 for the DeGray shape. \f$\nu_{i,k}\f$ is the eddy viscosity at interface \f$k\f$
(Chapter 7), \f$A^I\f$ the interface area (the plan area without a storage curve), \f$\delta\f$ the Kronecker delta, and \f$\beta^-_0 = 0\f$,
\f$\beta^+_{K-1} = 0\f$: there is no viscous exchange through the surface or the bed, where the wind
stress and the bed drag act instead. The bottom speed \f$\Vert \mathbf{u}^*_b \Vert\f$ is frozen from
the predictor before either component is solved, so the isotropic drag does not depend on the
axes. A cell with zero volume keeps its value (identity row). The matrix and its properties are in
@ref fvq_hydro_ch7_implicit_exchange "§7.5".

**Momentum audit.** With `InternalModeOptions::auditMomentum` (off by default) every column
accumulates, per step, the wind impulse \f$\Delta t\, \tau_s A^I_0\f$, the bed impulse, the
mode-adjustment impulse and energy, the wind work, the bed, viscous and implicit (backward-Euler)
dissipation, and the impulse and energy residuals of the vertical solve
(`MomentumColumnAudit`). It is a ledger for tests and diagnosis; it does not change the solution.

## 5.4 Mode adjustment and flux reconciliation {#fvq_hydro}

After `LayeredMesh::updateSurface` has placed the layers under the new external surface (Chapter 9),
`applyModeAdjustment` replaces the depth mean of the three-dimensional velocity with the external
velocity:

| | | | |
|---|---|---|---|
| \f[\tilde u_i = \frac{\sum_k \Delta z_{i,k}\, u_{i,k}}{\sum_k \Delta z_{i,k}}, \qquad u_{i,k} \leftarrow u_{i,k} + \left( \bar u_i - \tilde u_i \right)\f] | Mode adjustment (and the same for \f$v\f$) | (5-13) | |

with the new thicknesses. The external mode owns the depth-averaged transport; the internal mode
owns only the shear about it. The state store's \f$\eta\f$, \f$\bar u\f$ and \f$\bar v\f$ are then
copied from the external solver.

A velocity in the state store before `initialize` (the component's `initial_velocity_x_m_s` and
`initial_velocity_y_m_s`) has a depth mean of its own. `initialize` computes \f$\tilde u_i\f$ of (5-13)
from it and starts the external mode at that velocity, so the first adjustment leaves it unchanged; a
velocity set after `initialize` keeps only its departure from the external velocity.

`computeLayerFluxes` then builds the flux through every interior edge in every layer from the
adjusted velocities, and corrects it to the transport the external mode delivered:

| | | | |
|---|---|---|---|
| \f[q^{0}_{e,k} = \left[ \frac{\mathbf{u}_{L,k} + \mathbf{u}_{R,k}}{2} \cdot \mathbf{n}_e \right] \bar h_{e,k}\, L_e, \qquad \bar h_{e,k} = \frac{\Delta z_{L,k} + \Delta z_{R,k}}{2}\f] | Raw layer flux | (5-14) | |
| \f[q_{e,k} = q^{0}_{e,k} + \left( Q_e - \sum_{m} q^{0}_{e,m} \right) \frac{\bar h_{e,k}}{\sum_m \bar h_{e,m}}, \qquad Q_e = \frac{\mathcal{V}^{\mathrm{acc}}_e}{T^{\mathrm{acc}}}\f] | Reconciled layer flux | (5-15) | |

\f$Q_e\f$ is the time-averaged external transport (4-17). The deficit is distributed in proportion to
layer thickness, which is a uniform velocity correction across the depth, so the vertical shear the
internal mode computed survives. Boundary edges carry \f$q_{e,k} = 0\f$; water crossing an open
boundary enters the cells as a placed source (Chapter 11).

**Example.** An interior edge with two layers of equal thickness has raw fluxes 0.04 and
0.02 m³/s, and the external mode moved 0.08 m³/s on average over the step. The deficit is
0.08 − 0.06 = 0.02 m³/s, split equally: the reconciled fluxes are 0.05 and 0.03 m³/s, summing to
the external transport while keeping the 0.02 m³/s difference between the layers. A scalar crossing
this edge is transported on these same fluxes.

Because both (5-13) and (5-15) weight by thickness rather than by volume, in a column with a storage
curve the depth mean they enforce is the rectangular-section mean, not the volume mean.
`MomentumGeometry.TaperedViscosityMatchesIndependentTwoBoxImpulse` measures the resulting
mode-adjustment impulse in a tapered column instead of hiding it.

## 5.5 Vertical flux from continuity {#fvq_hydro_ch5_vertical_flux}

`diagnoseVerticalFlux(dt)` integrates the cell continuity (2-12) from the bed upward. With
\f$\omega_{i,K} = 0\f$ at the bed, for \f$k = K - 1, \dots, 0\f$:

| | | | |
|---|---|---|---|
| \f[A_i\, \omega_{i,k} = A_i\, \omega_{i,k+1} - \sum_{e \in i} \chi_{i,e}\, q_{e,k} - \frac{V^{n+1}_{i,k} - V^n_{i,k}}{\Delta t} + S_{i,k}\f] | Vertical volume flux through interface \f$k\f$ (positive up) | (5-16) | |

\f$S_{i,k}\f$ is the placed source of the cell (m³/s), from the placement of §1.4 stage 4, or of
stage 13 when structures or open boundaries restated their discharges, and the sum runs over all edges (boundary layer fluxes are zero). Whatever does not
leave sideways, does not accumulate and did not arrive as a source passes vertically. At the
surface the result \f$\omega_{i,0}\f$ must vanish if the internal fluxes agree with the external mode:
the external mode moved \f$Q_e\f$, the layer fluxes sum to \f$Q_e\f$, and the column source totals the
external mode received are the same numbers the cells received. The largest
\f$\vert \omega_{i,0} \vert\f$ is recorded as `surfaceFluxResidual` (m/s), the largest
\f$\vert \omega \vert\f$ as `maxVerticalFlux`, and \f$\omega_{i,0}\f$ is then set to zero so transport
sees an exactly closed budget. \f$\omega\f$ is a volume flux per **plan** area; where the interface
area differs (Chapter 9) the speed at which water crosses the interface is
\f$\omega A_i / A^I_{i,k}\f$.

## 5.6 Internal time step {#fvq_hydro_ch5_timestep}

`stableTimeStep()` combines a horizontal limit, a vertical limit and the withdrawal limit:

| | | | |
|---|---|---|---|
| \f[c_h = \max\left( \max_{\mathrm{cells}} \Vert \mathbf{u}_{i,k} \Vert,\ \sqrt{g' H_{\max}} \right), \qquad g' = \frac{g\,(\rho_{\max} - \rho_{\min})}{\rho_0}, \qquad \Delta t_h = \frac{C_r\, d_{\min}}{c_h}\f] | Horizontal advection and internal wave | (5-17) | |
| \f[\Delta t_v = C_r \min_{i,k} \frac{\Delta z_{i,k}}{\max\left( \vert \omega_{i,k} \vert \frac{A_i}{A^I_{i,k}},\ \vert \omega_{i,k+1} \vert \frac{A_i}{A^I_{i,k+1}} \right)}\f] | Vertical advection | (5-18) | |
| \f[\Delta t = \min\left( \min\left( \max(\min(\Delta t_h, \Delta t_v), \Delta t_{\min}),\ \Delta t_{\max} \right),\ \Delta t_{wd} \right)\f] | Internal step | (5-19) | |

\f$C_r\f$ is `cflNumber` (default 0.5, valid range (0, 1]), \f$d_{\min}\f$ the smallest interior
centroid distance (3-4), \f$\rho_{\max}, \rho_{\min}\f$ the extremes over the **whole domain**, and
\f$H_{\max}\f$ the deepest column. The domain-wide contrast matters: a lock exchange starts with every
column internally uniform, so a column-local contrast would see no internal wave and allow the maximum
step, which is unstable from the first step. \f$\sqrt{g' H_{\max}}\f$ is an upper bound on the
two-layer internal wave speed \f$\sqrt{g' h_1 h_2 / H}\f$, by at least a factor of two.
\f$\Delta t_h\f$ is \f$\Delta t_{\max}\f$ when there is no speed or no interior edge.

The vertical limit is usually the binding one: layers are metres thick where cells are tens of metres
wide. Its \f$\omega\f$ is the previous step's, converted from plan area to interface area, which in
the DeGray model's near-bed layers (interface area as little as 0.8% of plan area) changes the speed
by up to a factor of 125. The lag is benign: `verification/interfaces/vertical_cfl_selfreference.cpp`
measured the diagnosed \f$\vert \omega \vert\f$ flat to within 1.06× over a fortyfold change in step
size, and exactly zero at rest.

\f$\Delta t_{\min}\f$ and \f$\Delta t_{\max}\f$ are `minTimeStep` (0.001 s) and `maxTimeStep` (300 s;
composition `maximum_time_step_s`). The withdrawal limit \f$\Delta t_{wd}\f$ of Chapter 10 is applied
after the clamp and is never raised to the floor. The diagnostics record which limit bound and where:
`limitingColumn`, `limitingLayer`, `limitingSpeed` and `limitIsVertical`.

A step raised to \f$\Delta t_{\min}\f$ violates the advective or vertical limit. Every
`stableTimeStep()` call records \f$\min(\Delta t_h, \Delta t_v)\f$ before the floor as
`requestedTimeStep`, and `advance` counts each step it takes longer than that as `clampedSteps`,
accumulating from `initialize`. A step shortened by \f$\Delta t_{wd}\f$ or by a target time is not
counted. Nor is a step that `step()` subdivides; its nested `advance` counts its own steps.

## 5.7 Step control and retries

Three conditions make `step(dt)` hand its interval to `advance(dt)`, which subdivides it:

1. A scheduled control changes strictly inside the step (Chapter 11).
2. The placed withdrawals give \f$\Delta t_{wd} < \Delta t\f$ (Chapter 10).
3. After the subcycle, the actual mean withdrawal of head-rated structures or open boundaries gives
   \f$\Delta t_{wd} < \Delta t\f$. The checkpoint taken before the subcycle is restored, the maximum
   step is capped at \f$\Delta t_{wd}\f$, the interval is re-run by `advance`, and the cap is lifted.

Direct callers of `step` therefore never take a step that a scheduled change, a cell depletion limit
or the actual withdrawal would forbid (`GrossTurnover.NetZeroFirstStepStaysPositiveAndRefinesToTankOracle`).

## 5.8 Options and messages

| Option (`InternalModeOptions`) | Default | Composition | C API (`FVQ_Options`) |
|---|---|---|---|
| `gravity` | 9.80665 m/s² | — | `gravity` |
| `referenceDensity` | 1000 kg/m³ | — | `referenceDensity` |
| `coriolis` | 0 1/s | — | `coriolis` |
| `horizontalViscosity` | 0 m²/s | — | `horizontalViscosity` |
| `manningN` | 0.03 s/m^(1/3) | mesh package `roughness` (per face) | `manningN` |
| `windStressX`, `windStressY` | 0 Pa | meteorology section | `windStressX`, `windStressY` |
| `cflNumber` | 0.5 | — | `cflNumber` |
| `minTimeStep`, `maxTimeStep` | 0.001 s, 300 s | `maximum_time_step_s` | `minTimeStep`, `maxTimeStep` |
| `auditMomentum` | false | — | — |

The mixing options are in Chapter 7, the horizontal diffusivity in Chapter 8, the salinity species in
Chapter 6. `setManning(values)` sets per-column roughness for both the external friction and the
internal bed drag ("roughness requires one value per initialized column"; "roughness must be finite
and nonnegative"). `setPressureClosure` replaces the closure.

**Initialization refusals.** "internal mode needs a layered mesh with at least one layer"; "state
store was allocated for a different mesh"; "gravity and reference density must be positive"; "the
Courant number must lie in (0, 1]"; "column c is dry; the internal mode requires every column to be
wet (three-dimensional wetting and drying is deferred to F3.4)". **Step refusals.** "internal time
step must be positive"; "advance duration must be non-negative"; "internal mode has not been
initialized".

## 5.9 Diagnostics

| Field | Meaning |
|---|---|
| `timeStep`, `steps`, `externalSteps` | last internal step (s); internal steps in the last `advance`; external substeps in the last step |
| `surfaceFluxResidual` | \f$\max_i \vert \omega_{i,0} \vert\f$ before it is zeroed (m/s) |
| `maxVerticalFlux`, `maxHorizontalVelocity` | largest \f$\vert \omega \vert\f$ and \f$\Vert \mathbf{u} \Vert\f$ |
| `totalVolume` | sum of cell volumes (m³) |
| `maxRichardson` | largest gradient Richardson number (Richardson closure only) |
| `limitingColumn`, `limitingLayer`, `limitingSpeed`, `limitIsVertical` | which limit set the last stable step, and where |
| `requestedTimeStep`, `clampedSteps` | last stable step before the floor (s); steps raised to the floor since `initialize` |

`profile()` returns accumulated wall-clock time per stage (density, pressure, forcing, external,
momentum, geometry, fluxes, transport, settling, reactions, total), in nanoseconds.

## 5.10 Assumptions and limitations

- **Hydrostatic.** No non-hydrostatic closure exists.
- **First-order momentum advection** with the previous step's fluxes; the raw layer flux (5-14) uses
  the arithmetic mean of the two cells' velocities.
- **Thickness-weighted means.** In a tapered column (5-13) and (5-15) enforce the
  rectangular-section mean, not the volume mean.
- **Bed drag area.** Both modes now use the same friction depth, but the external friction acts over
  the plan area and the internal drag only through the bed interface \f$A^I_{i,K}\f$. The external
  mode owns the depth mean, so the internal drag shapes only the near-bed shear and the k–ε bed
  friction velocity.
- **Numerical depth-mean current.** The mode adjustment takes the external depth mean, which
  includes the current a held surface slope carries (§4.12). The internal velocities, the internal
  bed drag and the k–ε bed friction velocity include it; the layer transports, which follow the
  external edge volumes, do not.
- **Conservative internal-wave estimate.** (5-17) uses the domain-wide contrast and the deepest
  column, so it can be much more restrictive than the actual internal wave.

## 5.11 Verification

@image html fvq_seiches.svg "Closed-end oscillations in two separate analytical benchmark basins: the barotropic seiche and the two-layer internal seiche. The horizontal axes show how far apart the surface and interface time scales are." width=740px

| Test or case | What it shows |
|---|---|
| `PressureClosure.FlatBedUniformStratificationIsExactlyZero` | A horizontally uniform profile gives exactly zero acceleration |
| `PressureClosure.SlopingBedErrorConvergesUnderVerticalRefinement` | Over a sloping bed the residual is below \f$10^{-4}\f$ m/s² and at least halves with each refinement |
| `PressureClosure.TiltedSurfaceOverHomogeneousWaterIsExactlyZero` | The anomaly form: exactly zero at \f$\rho_0\f$, the Boussinesq residual at a realistic density |
| `PressureClosure.RespondsToAHorizontalDensityContrast` | A 20 °C front gives more than \f$10^{-3}\f$ m/s² |
| `PressureGeometry.LinearDensityAtRestOverASteepBedStepIsBalanced` | Linear density over a step from 4 m to 20 m: below \f$10^{-12}\f$ m/s² at 4, 8, 16 and 32 layers (one-sided slopes and the sidewall rule) |
| `InternalMode.HomogeneousBasinOverSteepBedStaysAtRest`, `InternalMode.StratifiedBasinOnAFlatBedStaysAtRest` | Speeds below \f$10^{-9}\f$ m/s, residual below \f$10^{-10}\f$ m/s, stratification kept within \f$10^{-3}\f$ °C |
| `InternalMode.SurfaceContinuityResidualVanishes` | Under 0.5 Pa wind the residual stays below \f$10^{-10}\f$ m/s every step |
| `InternalMode.UniformTracerStaysUniformUnderForcing`, `InternalMode.TracerMassIsConserved`, `InternalMode.WaterVolumeIsConserved` | Uniform field kept to \f$10^{-9}\f$; tracer mass and water volume conserved to \f$10^{-10}\f$ relative |
| `InternalMode.QuiescentStratifiedBasinOverSteepBathymetryStaysNearlyAtRest` | Spurious velocity bounded (measured about 0.011 m/s, bound 0.05 m/s) on a mesh that passes the Haney screening |
| `InternalMode.TwoLayerSeichePeriodMatchesLinearTheory` | Period \f$2L/\sqrt{g' h_1 h_2 / H}\f$ within 15% (measured bias about +8% with MUSCL transport, +19% with upwind) |
| `InternalMode.LockExchangeFrontSpeedMatchesGravityCurrentTheory` | Front speed \f$0.5\sqrt{g' H}\f$ within 35% (measured about −19%) |
| `InternalMode.TimeStepAccountsForHorizontalDensityContrast` | A lock exchange's first step is below 30 s |
| `InternalMode.AStepForcedUpToTheFloorIsCounted` | A 12 s floor over the lock exchange's 9.3 s limit: three steps, three counted, `requestedTimeStep` below 12 s; none at the default floor |
| `InternalMode.InitialDepthMeanVelocitySurvivesTheFirstStep`, `ReservoirContract.AnInitialVelocityKeepsItsDepthMean` | A uniform 0.1 m/s set before `initialize` keeps its depth mean through the first step (to \f$10^{-12}\f$ away from the end walls), in the solver and through the component |
| `InternalMode.CoriolisReachesTheDepthMean`, `MomentumGeometry.CoriolisTurnsTheShearWithoutAmplifyingIt` | A uniform flow rotates in the depth mean (\f$\bar v = -0.1\f$ m/s after a quarter inertial period, to \f$10^{-4}\f$), and a shear keeps its amplitude to \f$10^{-12}\f$ over 200 steps of 300 s (forward Euler gave 0.11037 for 0.1) |
| `InternalMode.AGustOverAStratifiedTaperingReservoirDoesNotDrainAColumn` | DeGray's day-96.75 gust sequence over a tapering stratified basin leaves every column wet |
| `InternalMode.ALaterallyAveragedBasinOverturnsHarderThanAWideOne` | A one-cell-wide basin carries more heat below the thermocline under wind than a wide one |
| `Hypsography.ModeConsistencyHoldsOnAHypsographicMesh`, `BoundaryTransport.ModeConsistencySurvivesAnOpenBoundary` | Residual below \f$10^{-10}\f$ m/s with a storage curve and with an open boundary |
| `MomentumGeometry.WindShearUsesSurfaceContactAreaAndActualTopStorage`, `MomentumGeometry.BottomDragUsesBedContactAreaAndPreservesVectorDirection` | The surface and bed rows of (5-10) to \f$10^{-12}\f$ |
| `MomentumGeometry.BottomDragUsesTheExternalFrictionDepth` | (5-12) on the tapered column with the conveyance depth 2.483899 m: the bed-layer velocity decays by 0.380334 to \f$10^{-12}\f$ (0.418409 with the column depth) |
| `verification/scenarios.cpp`: internal seiche, lock exchange | Animated comparisons with two-layer theory and gravity-current theory |

## 5.12 Source map

| Step | File | Function |
|---|---|---|
| Column integrals, slopes, Green–Gauss | [pressureclosure.cpp](../../../../../src/hydro/pressureclosure.cpp) | `HydrostaticPressureClosure::prepareColumns`, `columnIntegral`, `baroclinicAcceleration` |
| Depth-mean body acceleration | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::step` (stage 3) |
| Internal momentum | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::advanceMomentum`, `bottomDragCoefficient` |
| Mode adjustment | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::applyModeAdjustment` |
| Layer fluxes | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::computeLayerFluxes` |
| Vertical flux | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::diagnoseVerticalFlux` |
| Internal time step | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::stableTimeStep` |
| Closure interface | [pressureclosure.h](../../../../../include/fvqual/hydro/pressureclosure.h) | @ref FVQual::Hydro::IPressureClosure, @ref FVQual::Hydro::HydrostaticPressureClosure |
