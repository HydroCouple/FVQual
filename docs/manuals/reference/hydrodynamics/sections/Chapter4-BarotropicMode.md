@page fvq_hydro_ref_ch4_barotropic Chapter 4: Barotropic (External) Mode

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

The external mode solves the depth-integrated equations (2-8) and (2-9) on the horizontal mesh. It
carries the surface gravity wave, which sets the shortest time scale in the model, and it owns the
depth-averaged transport: the internal mode takes its free surface, its depth-averaged velocity and
the edge volumes it accumulates. The solver is @ref FVQual::Hydro::BarotropicSolver. It is a
first-order Godunov scheme in conserved variables: an HLLC approximate Riemann solver at every edge,
the hydrostatic reconstruction of Audusse et al. (2004) for well-balancing over an irregular bed,
semi-implicit Manning friction, and explicit forward-Euler time stepping at an adaptive Courant
limit. It allocates nothing per step and needs no linear solve.

## 4.1 Scope

This chapter covers the external solver as the internal mode drives it: the conserved update and its order of operations, the reconstruction and Riemann flux, the forcing and friction terms, positivity, the boundary edges, the Courant limit and the edge-volume accumulation. Storage curves and the conveyance depth are in @ref fvq_hydro_ref_ch9_storage "Chapter 9"; the open-boundary ghost states in @ref fvq_hydro_ref_ch11_boundaries "Chapter 11". The external solver can also run on its own, which is how most of its tests use it.

## 4.2 Variables and the conserved update {#fvq_external}

Each column \f$i\f$ carries the conserved state
\f$\left(H_i,\ H_i\bar u_i,\ H_i\bar v_i\right)\f$: depth (m) and depth-integrated momentum
\f$H\bar{\mathbf{u}}\f$ (m²/s), with \f$\bar{\mathbf{u}} = (\bar u, \bar v)\f$ the depth-averaged velocity
of Chapter 2. The primitive state \f$\eta_i = b_i + H_i\f$, \f$\bar u_i = (H\bar u)_i/H_i\f$,
\f$\bar v_i = (H\bar v)_i/H_i\f$ is recomputed from it after every substep. One substep of length \f$\Delta t\f$, `BarotropicSolver::step(dt)`,
does the following:

1. **Refresh level-driven sources.** Under the internal mode a source updater is always installed. It
   re-rates every hydraulic structure against the current surface \f$\eta^n\f$ and overwrites the
   column sources \f$Q^{\mathrm{col}}_i\f$ (m³/s) with the refreshed totals (Chapter 10).
2. **Edge pass.** For every edge: rotate both states into the edge frame, build the exterior ghost
   state on a boundary edge (§4.7), reconstruct the depths at the edge (§4.3), evaluate the HLLC flux
   (§4.4), rotate it back, and store the mass flux, the momentum flux and the two bed-pressure
   corrections. The edge volume flux is kept for the mode splitting (§4.9).
3. **Gather pass.** Every column sums the fluxes of its edges with the sign \f$\chi_{i,e}\f$ of (3-5).
4. **Continuity and flux update.** Depth and momentum are advanced by the flux divergence and the
   column source; withdrawals remove momentum with the water (§4.2, below); a negative depth is set to
   zero.
5. **Forcing and friction** (§4.5): wind stress, body acceleration, Coriolis rotation, then
   semi-implicit Manning friction. A column at or below the dry depth gets zero momentum and no forcing.
6. **Primitive reconstruction** (§4.6): clamp, dry cut-off, new surface.
7. **Accumulate** each edge's volume, advance the clock, record diagnostics.

For a column without a storage curve, stages 3 and 4 are

| | | | |
|---|---|---|---|
| \f[H_i^{*} = H_i^n - \frac{\Delta t}{A_i}\sum_{e \in i} \chi_{i,e} L_e F^{m}_e + \Delta t \frac{Q^{\mathrm{col}}_i}{A_i}\f] | Continuity | (4-1) | |
| \f[(H\bar{\mathbf{u}})_i^{*} = (H\bar{\mathbf{u}})_i^n - \frac{\Delta t}{A_i}\sum_{e \in i} \chi_{i,e} L_e \left(\mathbf{F}^{p}_e + c_{i,e}\, \mathbf{n}_e\right) + \Delta t \frac{\min(Q^{\mathrm{col}}_i, 0)}{A_i}\, \bar{\mathbf{u}}_i^n\f] | Momentum | (4-2) | |
| \f[c_{i,e} = \frac{g}{2}\left( H_i^2 - H_{i,e}^{*2} \right)\f] | Bed-pressure correction of the side owned by \f$i\f$ | (4-3) | |

\f$A_i\f$ is the plan area (m²), \f$L_e\f$ the edge length (m), \f$F^m_e\f$ the mass flux per unit
edge length (m²/s) and \f$\mathbf{F}^p_e\f$ the Cartesian momentum flux per unit length (m³/s²),
both in the direction of \f$\mathbf{n}_e\f$. \f$H_{i,e}^{*}\f$ is the depth of column \f$i\f$
reconstructed at edge \f$e\f$ (4-4). The withdrawal term carries the old velocity out with the
water, so a withdrawal lowers the depth without accelerating the remaining water; an inflow
(\f$Q^{\mathrm{col}}_i > 0\f$) adds water with no momentum and so dilutes the velocity. After the update,
\f$H_i^* \leftarrow \max(H_i^*, 0)\f$.

With a storage curve the continuity update advances volume instead of depth, and the stage follows
by inverting the curve (Chapter 9):

\f[
V_i^{*} = \mathcal{V}_i(\eta_i^n) + \Delta t\left( -\sum_{e \in i} \chi_{i,e} L_e F^m_e + Q^{\mathrm{col}}_i \right),
\qquad \eta_i^{*} = \mathcal{V}_i^{-1}\left( \max(V_i^*, 0) \right),
\qquad H_i^{*} = \eta_i^{*} - b_i .
\f]

\f$\mathcal{V}_i(\eta)\f$ is the volume the curve holds between the bed and \f$\eta\f$ (m³). The
momentum update is (4-2) unchanged, with the withdrawal rate divided by the curve's area at
\f$\eta^n\f$ instead of \f$A_i\f$. Advancing volume makes the external stage and the internal mode's
cell volumes the same integral of the same curve, so the mode-consistency residual stays at
round-off; updating the stage with the area at the start of the step instead left an error of order
\f$(\Delta\eta)^2\, dA/dz\f$, which the source records as a residual of \f$7.7 \times 10^{-7}\f$ instead of
round-off.

## 4.3 Hydrostatic reconstruction and the still-water property {#fvq_hydro_ch4_reconstruction}

At each edge the two depths are reconstructed against the higher of the two beds (Audusse et al.,
2004):

| | | | |
|---|---|---|---|
| \f[z_e^{*} = \max(b_L, b_R), \qquad H_{K,e}^{*} = \max\left(0,\ \eta_K - z_e^{*}\right), \quad K \in \{L, R\}\f] | Hydrostatic reconstruction | (4-4) | |

The velocities are not reconstructed; the edge states are \f$(H^*_{K,e}, u_{n,K}, u_{t,K})\f$. On a
boundary edge the exterior bed is the interior bed, so \f$z_e^* = b_L\f$ and both depths keep their
values: an open boundary is a cut through the domain, not a step in the bathymetry.

The flux \f$\mathbf{F}^p_e\f$ is evaluated from the reconstructed depths, and each side then adds its
own correction (4-3). At rest (\f$\eta_L = \eta_R\f$, zero velocity) both reconstructed depths are
equal, the HLLC flux reduces to the pressure term \f$\frac{g}{2} H_e^{*2}\mathbf{n}_e\f$, and the
corrected flux seen by column \f$i\f$ through every one of its edges is
\f$\frac{g}{2}H_i^2\mathbf{n}_e\f$. Summed over the closed polygon,
\f$\sum_e \chi_{i,e} L_e \mathbf{n}_e = 0\f$, so the momentum change is exactly zero over any bed:
a lake at rest stays at rest to round-off, including across emergent islands. The bed-slope source
\f$-gH\nabla b\f$ of (2-9) is carried entirely by the corrections; there is no separate cell-centered
slope term. On a wall or boundary edge the exterior side has no correction.

## 4.4 The HLLC flux {#fvq_hydro_ch4_hllc}

**Edge frame.** With \f$\mathbf{n}_e = (n_x, n_y)\f$, the normal and tangential velocities are
\f$u_n = \bar u n_x + \bar v n_y\f$ and \f$u_t = -\bar u n_y + \bar v n_x\f$. The physical flux of an edge state is

| | | | |
|---|---|---|---|
| \f[\mathbf{F}(H, u_n, u_t) = \left( H u_n,\ \ H u_n^2 + \frac{1}{2} g H^2,\ \ H u_n u_t \right)\f] | Mass, normal and tangential momentum flux | (4-5) | |

**Dry sides.** A side is dry when its reconstructed depth is at or below the dry depth
\f$h_{\mathrm{dry}}\f$ (`BarotropicOptions::dryDepth`, \f$10^{-3}\f$ m). With both sides dry the flux
is zero. With one side dry the signal speeds bound the wetting front by the rarefaction-tail speed
\f$u \mp 2c\f$, with \f$c_K = \sqrt{g H_K^*}\f$:

\f[
\mathrm{dry\ left:}\ \ S_L = u_{n,R} - 2c_R,\ S_R = u_{n,R} + c_R; \qquad
\mathrm{dry\ right:}\ \ S_L = u_{n,L} - c_L,\ S_R = u_{n,L} + 2c_L .
\f]

**Wet sides.** Both sides wet use the adaptive two-rarefaction estimate with shock corrections
(Toro, 2001):

| | | | |
|---|---|---|---|
| \f[h_{\star} = \frac{1}{g}\left[ \frac{1}{2}(c_L + c_R) + \frac{1}{4}(u_{n,L} - u_{n,R}) \right]^2\f] | Star-depth estimate | (4-6) | |
| \f[\zeta_K = \sqrt{\frac{(h_\star + H^*_K)\, h_\star}{2 H_K^{*2}}} \ \mathrm{if}\ h_\star > H_K^*, \quad \zeta_K = 1\ \mathrm{otherwise}\f] | Shock factor | (4-7) | |
| \f[S_L = u_{n,L} - c_L \zeta_L, \qquad S_R = u_{n,R} + c_R \zeta_R\f] | Signal speeds | (4-8) | |

**Flux.** If \f$S_L \ge 0\f$ the flux is \f$\mathbf{F}_L\f$; if \f$S_R \le 0\f$ it is
\f$\mathbf{F}_R\f$. Otherwise the mass and normal-momentum components are the HLL average and the
tangential component is upwinded across the contact wave (Harten et al., 1983; Toro et al., 1994):

| | | | |
|---|---|---|---|
| \f[F^{(j)} = \frac{S_R F^{(j)}_L - S_L F^{(j)}_R + S_L S_R \left( q^{(j)}_R - q^{(j)}_L \right)}{S_R - S_L}, \quad j \in \{m, n\}\f] | HLL mass and normal momentum; \f$q^{(m)} = H^*\f$, \f$q^{(n)} = H^* u_n\f$ | (4-9) | |
| \f[S_{\star} = \frac{S_L H^*_R (u_{n,R} - S_R) - S_R H^*_L (u_{n,L} - S_L)}{H^*_R (u_{n,R} - S_R) - H^*_L (u_{n,L} - S_L)}\f] | Contact speed | (4-10) | |
| \f[F^{(t)} = F^{(m)} \times \left\{ \begin{array}{ll} u_{t,L} & S_\star \ge 0 \\ u_{t,R} & S_\star < 0 \end{array} \right.\f] | Tangential momentum | (4-11) | |

The Cartesian momentum flux is \f$F^p_x = F^{(n)} n_x - F^{(t)} n_y\f$,
\f$F^p_y = F^{(n)} n_y + F^{(t)} n_x\f$. Resolving the contact keeps tangential momentum from
smearing across shear layers (wind-driven gyres, inflow jets), which an HLL flux would diffuse. No
entropy fix is applied. In the subsonic branch with at least one wet side the denominator of (4-10)
is strictly negative, so the contact speed is always defined.

## 4.5 Forcing and friction {#fvq_hydro_ch4_friction}

After the flux update, each column with \f$H_i > h_{\mathrm{dry}}\f$ receives, in this order:

| | | | |
|---|---|---|---|
| \f[(H\bar{\mathbf{u}})_i \leftarrow (H\bar{\mathbf{u}})_i + \Delta t\, \frac{\vec{\tau}_{s,i}}{\rho_0}\f] | Surface wind stress | (4-12) | |
| \f[(H\bar{\mathbf{u}})_i \leftarrow (H\bar{\mathbf{u}})_i + \Delta t\, H_i\, \bar{\mathbf{a}}_{bc,i}\f] | Depth-distributed body acceleration | (4-13) | |
| \f[\begin{pmatrix} H\bar u \\ H\bar v \end{pmatrix}_i \leftarrow \frac{1}{1 + \alpha^2} \begin{pmatrix} 1 - \alpha^2 & 2\alpha \\ -2\alpha & 1 - \alpha^2 \end{pmatrix} \begin{pmatrix} H\bar u \\ H\bar v \end{pmatrix}_i, \qquad \alpha = \tfrac{1}{2} f \Delta t\f] | Coriolis rotation, trapezoidal | (4-14) | |
| \f[D_i = \frac{g\, n_{M,i}^2 \Vert \bar{\mathbf{u}}_i \Vert}{h_{f,i}^{4/3}}, \qquad (H\bar{\mathbf{u}})_i \leftarrow \frac{(H\bar{\mathbf{u}})_i}{1 + \Delta t\, D_i}\f] | Semi-implicit Manning friction | (4-15) | |

\f$\vec{\tau}_s\f$ is the wind stress (Pa): the scalar `windStressX/Y` of the options, or a per-column
array set with `setWindStress`, which the internal mode always uses (Chapter 11). \f$\rho_0\f$ is
`BarotropicOptions::waterDensity`, which the internal mode sets to its reference density.
\f$\bar{\mathbf{a}}_{bc}\f$ (m/s²) is the body acceleration set with `setBodyAcceleration`: under the
internal mode, the thickness-weighted column mean of the baroclinic acceleration (Chapter 5). The wind
stress is not folded into the body acceleration: a body force is multiplied by the evolving depth
\f$H\f$, so \f$\tau/(\rho_0 H^n)\f$ applied that way would become \f$\tau H/(\rho_0 H^n)\f$ during the
subcycle, a stress that grows as the column deepens.

(4-14) is the trapezoidal rule for \f$d(H\bar u)/dt = fH\bar v\f$, \f$d(H\bar v)/dt = -fH\bar u\f$, with
\f$f\f$ the Coriolis parameter (`BarotropicOptions::coriolis`, 1/s, default 0; the internal mode passes
its own `coriolis`). The matrix is orthogonal, so it turns the transport without changing its
magnitude: an inertial oscillation keeps its amplitude, where forward Euler would multiply it by
\f$\sqrt{1 + (f\Delta t)^2}\f$ every substep. Its phase lags the exact rotation by about
\f$(f\Delta t)^3/12\f$ rad per substep. The rotation commutes with the isotropic friction factor of
(4-15), so their order does not matter. It is skipped when \f$f = 0\f$, which leaves such runs
bit-identical to runs without the term.

In (4-15) \f$\bar{\mathbf{u}}_i\f$ is the velocity after the flux, wind, body and Coriolis updates, \f$n_{M,i}\f$ the
column's Manning coefficient (default 0.03 s/m^(1/3), overridden per column by `setManning`) and
\f$h_{f,i}\f$ the friction depth: \f$H_i\f$ for a prismatic column, or the conveyance depth
\f$h_{c,i}\f$ of Chapter 9 when the column has a storage curve and \f$h_c > h_{\mathrm{dry}}\f$. The
factor \f$1/(1 + \Delta t D)\f$ lies in \f$(0, 1]\f$, so friction can bring the flow to rest but
never reverse or amplify it, however thin the water. Friction is skipped when it is disabled
(`frictionEnabled`, on under the internal mode), when \f$n_M \le 0\f$, or when the speed is zero. The
friction law is the wide-channel Manning form, \f$S_f = n_M^2\, \bar{\mathbf{u}} \Vert \bar{\mathbf{u}} \Vert / H^{4/3}\f$.

## 4.6 Positivity and dry columns {#fvq_hydro_ch4_positivity}

`reconstructPrimitives` runs after the forcing and on initialization. It sets a negative depth to
zero, computes \f$\bar u = (H\bar u)/H\f$ and \f$\bar v = (H\bar v)/H\f$ only where \f$H > h_{\mathrm{dry}}\f$, and
elsewhere sets momentum and velocity to zero, so a thin film cannot produce a large velocity by
dividing a small discharge by a small depth. A dry column also contributes nothing to the Courant
sum. Together with the dry-front signal speeds of §4.4, this keeps the depth non-negative under the
Courant limit. Clamping a negative depth to zero adds the missing water, so volume conservation to
round-off holds only for steps that respect the limit; a step forced up to the floor (§4.8) can
break it.

## 4.7 Boundary edges

An unpaired edge is a **wall** unless an open boundary has been assigned to it. A wall is the mirror
state: same depth, normal velocity reversed, tangential velocity kept, so there is no flux of water
through it and the tangential momentum is not resisted (free slip). An open boundary builds its
ghost state from the boundary type and the outgoing Riemann invariant of the interior; the four types
(wall, transmissive, stage, inflow) and their characteristic treatment are in
@ref fvq_hydro_ref_ch11_boundaries "Chapter 11". The water a boundary passes is tallied per boundary
as \f$-\sum_{e} \Phi_e\f$ over its edges (positive into the domain), `boundaryFlux(index)`, for the
last substep.

## 4.8 Time-step control {#fvq_hydro_ch4_timestep}

`stableTimeStep()` sums, for every wet column, the wave speed over all of its edges — wall and
boundary edges included, which is conservative — and takes the most restrictive column:

| | | | |
|---|---|---|---|
| \f[\Delta t_e = C^e_r \min_{i\ \mathrm{wet}} \frac{A^{\mathrm{hold}}_i}{\sum_{e \in i} L_e\left( \vert u_{n,i} \vert + \sqrt{g H_i} \right)}\f] | External Courant limit | (4-16) | |

\f$C^e_r\f$ is `BarotropicOptions::cflNumber` (default 0.45, which leaves headroom for wetting
fronts; valid range (0, 1]). \f$A^{\mathrm{hold}}_i = A_i\f$ for a prismatic column. With a storage
curve it is \f$\min\left(A_i(\eta_i),\ \mathcal{V}_i(\eta_i)/H_i\right)\f$, the mean plan area of the
water actually held: in a basin that narrows with depth the surface area overstates the water
available; the source records that a step sized on it drained shallow columns of the DeGray model within one step under
strong wind. The result is clamped to \f$[\Delta t_{\min}, \Delta t_{\max}]\f$
(`minTimeStep` \f$10^{-6}\f$ s, `maxTimeStep` 60 s). A completely dry domain returns
\f$\Delta t_{\max}\f$.

A step clamped **up** to the floor violates the Courant condition. Every `stableTimeStep()` call
records the unclamped value (`BarotropicDiagnostics::requestedTimeStep`). `advance` counts each
substep it takes longer than that value (`clampedSteps`); the count accumulates from `initialize`,
so `timeStepFloorWasBinding()` stays true once a substep has been clamped. Results after a clamped
step are not trustworthy.

`advance(duration)` repeats \f$\Delta t = \min(\Delta t_e, t_{\mathrm{target}} - t)\f$ until the
target is reached, so the last substep is trimmed and the solver lands on the target time exactly,
then sets its clock to the target. The internal mode relies on this: its own clock and the external
clock must agree to the bit. After each substep `maxCourant` is recorded as
\f$C^e_r \Delta t / \Delta t_e\f$ evaluated on the new state.

## 4.9 Edge-volume accumulation for mode splitting {#fvq_hydro_ch4_accumulation}

The edge volume flux of each substep is \f$\Phi_e = F^m_e L_e\f$ (m³/s), positive from the left face
to the right face, computed from the reconstructed depths. The solver accumulates

| | | | |
|---|---|---|---|
| \f[\mathcal{V}^{\mathrm{acc}}_e = \sum_{\mathrm{substeps}} \Phi_e\, \Delta t, \qquad T^{\mathrm{acc}} = \sum_{\mathrm{substeps}} \Delta t\f] | Accumulated edge volume and interval | (4-17) | |

`resetFluxAccumulation()` clears both at the start of every internal step, so at its end
\f$\mathcal{V}^{\mathrm{acc}}_e / T^{\mathrm{acc}}\f$ is the time-averaged transport the external mode
actually delivered through edge \f$e\f$. The internal mode distributes it over the layers
(Chapter 5) and reads the open-boundary volumes from it (Chapter 11). Instantaneous end-of-step
fluxes would not do: the gravity wave the subcycle resolves largely cancels over an internal step.

## 4.10 Options and inputs

| Option (`BarotropicOptions`) | Symbol | Default | Under the internal mode |
|---|---|---|---|
| `gravity` | \f$g\f$ | 9.80665 m/s² | `InternalModeOptions::gravity` (C API `gravity`) |
| `waterDensity` | \f$\rho_0\f$ | 998.2 kg/m³ | `InternalModeOptions::referenceDensity`, 1000 kg/m³ |
| `manningN` | \f$n_M\f$ | 0.03 s/m^(1/3) | `InternalModeOptions::manningN`; per column from the mesh package `roughness` |
| `dryDepth` | \f$h_{\mathrm{dry}}\f$ | \f$10^{-3}\f$ m | default, not configurable |
| `cflNumber` | \f$C^e_r\f$ | 0.45 | default, not configurable |
| `minTimeStep`, `maxTimeStep` | | \f$10^{-6}\f$ s, 60 s | defaults, not configurable |
| `windStressX`, `windStressY` | \f$\tau_x, \tau_y\f$ | 0 Pa | replaced by the per-column stress the internal mode sets every step |
| `coriolis` | \f$f\f$ | 0 1/s | `InternalModeOptions::coriolis` (C API `coriolis`) |
| `frictionEnabled` | | true | true |

The standalone external solver also accepts per-column storage curves (`setHypsography`; under the
internal mode they are copied from the layered mesh), velocities (`setVelocity`), body
accelerations, wind stresses, column sources and open boundaries.

**Initialization messages.** "barotropic solver needs a mesh with at least one face"; "gravity and
water density must be positive"; "the Courant number must lie in (0, 1]"; "dryDepth must be
non-negative"; "time-step bounds must satisfy 0 &lt; minTimeStep &lt;= maxTimeStep"; per-array
"… must have one entry per column"; "manning roughness must be non-negative"; "time step must be
positive"; "advance duration must be non-negative".

## 4.11 Diagnostics

| Field (`BarotropicDiagnostics`) | Meaning |
|---|---|
| `timeStep`, `steps` | last substep (s); substeps in the last `advance` |
| `maxCourant` | \f$C^e_r \Delta t / \Delta t_e\f$ after the last substep |
| `totalVolume` | \f$\sum_i H_i A_i\f$ (m³) |
| `wetColumns` | columns with \f$H > h_{\mathrm{dry}}\f$ |
| `requestedTimeStep`, `clampedSteps` | unclamped stable step; substeps forced up to the floor since `initialize` |

`totalVolume` multiplies the depth at the column's bed by the plan area. For a column with a storage
curve that is not the volume the column holds; use the layered mesh's `totalVolume()` or the
process budget instead.

## 4.12 Assumptions and limitations

- **First order** in space (piecewise-constant states, no MUSCL reconstruction of depth) and in time
  (forward Euler). The Ritter dam-break front trails the analytical front and the lag does not shrink
  with refinement; the depth error away from the front converges at first order.
- **No horizontal viscosity, no differential advection** (Chapter 2).
- **Rotation without geostrophic balance.** The hydrostatic reconstruction keeps a lake at rest
  exact, but no state in which the Coriolis force balances a surface slope is preserved exactly; a
  geostrophic current drifts at the scheme's truncation error.
- **A held surface slope carries a numerical current.** The HLL mass flux (4-9) diffuses the surface
  at \f$(c/2)\Delta\eta\f$ per edge, so a slope held by a force that is not a flux (wind stress, a
  body force, Coriolis) is balanced at zero edge transport only when the cells carry a depth-mean
  current \f$U = c\,\Delta\eta/(2\bar H)\f$. It is uniform along a uniform slope and first order in
  the cell size: \f$5.7\times10^{-5}\f$ m/s in the §11.8 example, \f$2.5\times10^{-4}\f$ m/s for 1 Pa
  of wind over 50 m cells 10 m deep. The edge transport, and so every scalar's transport, is
  unaffected; the reported velocities and the bed drag computed from them see it.
- **Storage curves correct continuity and friction only.** The momentum flux, the pressure flux and
  the wave speed still use the depth at the column's bed and the plan area; there is no sub-grid or
  porosity formulation and no bank-pressure term. This is defensible where storage and buoyancy
  dominate (a reservoir), not for a fast, shallow flood wave down a valley.
- **Inflow carries no momentum.** A source adds water at zero velocity; an inflow with real momentum
  must enter through an open boundary (Chapter 11).
- **Clamped steps** break the Courant condition and, with it, positivity and conservation.

## 4.13 Verification

| Test or case | What it shows |
|---|---|
| `Barotropic.AHeldWindSetupCarriesTheNumericalCurrentItsSlopeImplies` | A wind setup held for an hour (1 Pa, 20 cells of 50 m, 10 m deep) carries \f$U = c\,\Delta\eta/(2H)\f$ in every cell to 1 %, while the edges pass less than \f$10^{-3}\f$ of the volume that velocity would carry; it pins the property of §4.12 |
| `Barotropic.LakeAtRestOverIrregularBedIsExact` | Still water over a sinusoidal bed: speeds below \f$10^{-13}\f$ m/s and depths unchanged to \f$10^{-12}\f$ m after 200 steps |
| `Barotropic.LakeAtRestWithEmergentBedIsExact` | The same with an island above the water line |
| `Barotropic.MassIsConservedInAClosedBasin` | A sloshing basin over 400 s: relative volume drift below \f$10^{-10}\f$ |
| `Barotropic.SeichePeriodMatchesLinearTheory` | Fundamental seiche period \f$2L/\sqrt{gH}\f$ within 5% |
| `Barotropic.SteadyWindSetupIsHeldAgainstTheAnalyticSlope` | A tilt \f$d\eta/dx = \tau/(\rho_0 g H)\f$ held within 10% under wind, and collapsing without it |
| `Barotropic.WindSetupIsReachedFromRestOverAShoalingBed` | Setup over a shoal within 35% of \f$\tau L \ln(H_d/H_s)/(\rho_0 g (H_d - H_s))\f$, depths bounded throughout |
| `Barotropic.AnImpulsiveGustOverATaperingBasinDoesNotEmptyIt` | The storage-limited Courant step keeps a tapering basin wet under a 0.25 Pa gust |
| `Barotropic.RitterDamBreakConvergesToTheAnalyticSolution` | Error falls with refinement (more than 2× over 4× refinement, below 5% at the finest), depth stays non-negative, front never runs ahead of theory |
| `Barotropic.CoriolisRotatesAUniformFlowInertially` | (4-14): a uniform 0.1 m/s flow with transmissive edges points the other way across the basin after a quarter of an inertial period (to \f$10^{-4}\f$ m/s) and keeps its speed to \f$10^{-9}\f$ relative after a full one |
| `Barotropic.StableTimeStepFollowsTheCflCondition` | (4-16) for still water: \f$0.45 A / (\mathrm{perimeter}\cdot\sqrt{gH})\f$ |
| `Barotropic.AdvanceLandsExactlyOnTheTargetTime` | Trimmed last substep |
| `Barotropic.EachSubstepForcedUpToTheFloorIsCountedOnce` | A 0.2 s floor over a 0.096 s Courant limit: five substeps, five counted, and a reporting call to `stableTimeStep()` counts none |
| `Barotropic.FrictionDissipatesFlowAndStaysStable` | \f$n_M = 0.2\f$ damps the peak speed below 30% of a frictionless control |
| `MacDonald.*` (4 tests) | A manufactured steady profile over a sloping bed with Manning friction: the exact profile is a fixed point (0.57 mm on 2 m), is recovered from a flat start, and converges under refinement |
| `Conveyance.LakeAtRestStaysExactWithColumnVaryingStorageCurves`, `Hypsography.StillWaterStaysStillOnAHypsographicMesh` | Well-balancing with storage curves |
| `verification/scenarios.cpp`: Ritter dam break, barotropic seiche, wind setup, MacDonald profile | Animated comparisons with the analytical solutions (`fvqual-verify`) |

## 4.14 Source map

| Step | File | Function |
|---|---|---|
| Substep and order | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::step` |
| Edge pass, reconstruction, corrections, gather | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::accumulateFluxes` |
| HLLC and physical flux | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `hllc`, `physicalFlux` (file-local) |
| Wind, body force, Coriolis, friction | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::applySourceTerms` |
| Positivity and dry cut-off | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::reconstructPrimitives` |
| Courant limit | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::stableTimeStep`, `advance` |
| Storage curve, conveyance depth | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `storageArea`, `storageVolume`, `stageFromStorage`, `conveyanceDepth` |
| Ghost states | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::ghostState` |
| Options and diagnostics | [barotropicsolver.h](../../../../../include/fvqual/hydro/barotropicsolver.h) | @ref FVQual::Hydro::BarotropicOptions, @ref FVQual::Hydro::BarotropicDiagnostics |
