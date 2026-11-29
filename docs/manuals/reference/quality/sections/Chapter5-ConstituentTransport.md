@page fvq_quality_ref_ch5_transport Chapter 5: Constituent Transport

@tableofcontents

## 5.1 Purpose and scope

This chapter documents how FVQual moves every transported species — temperature, conservative and
reactive constituents, water age — through the layered mesh: the conservative advection update, its
first-order and flux-corrected second-order forms, the loads carried by inflows and withdrawals, the
horizontal and vertical diffusion operators, the time-step limits that keep transport bounded, and
the ledger that accounts for every unit of mass. Benthic species are not transported. Settling is a
separate operator (@ref fvq_quality_ref_ch6_settling).

The design choice behind the chapter is strict conservation. A reservoir dissolved-oxygen or nutrient
study is a budget, and a transport scheme that loses a percent a month cannot answer it. FVQual
therefore transports inventories (concentration × volume) on volume fluxes that the hydrodynamics has
already made consistent with the motion of the free surface, and it bounds the second-order correction
with a limiter rather than clipping concentrations afterwards.

## 5.2 Governing equation

For a species with concentration \f$C\f$ the model solves, in each cell, the integral form of

\f[ \frac{\partial C}{\partial t} + \nabla\cdot(\mathbf{u}\,C) = \nabla_h\cdot(K_h\nabla_h C) + \frac{\partial}{\partial z}\!\left(K_z\frac{\partial C}{\partial z}\right) + \frac{q\,(C^{\mathrm{in}} - C)^{+}}{V} + \dots , \f]

where \f$\mathbf{u}\f$ is the three-dimensional velocity, \f$K_h\f$ and \f$K_z\f$ are the horizontal and
vertical eddy diffusivities, and the source term stands for the inflows and withdrawals of
Section 5.8. Over a cell of volume \f$V\f$ the integral form is the inventory balance

\f[ \frac{\mathrm{d}}{\mathrm{d}t}(V C) = -\sum_{\mathrm{faces}} F\,C_{\mathrm{face}} + \mathrm{diffusive\ fluxes} + \mathrm{loads} , \f]

with \f$F\f$ the volume flux through each face. Reactions are applied afterwards by operator splitting
(@ref fvq_quality_ref_ch8_integration).

## 5.3 Order of operations, species by species

`InternalModeSolver::transportScalars` loops over the species in registry order and skips benthic
ones. For each transported species \f$s\f$:

1. **Internal transfers.** Each active transfer sets its outfall's concentration of \f$s\f$ to the
   placement-weighted mean its intake is drawing (`TransferSet::carry`), so the water that arrives is
   the water that left.
2. **Open-boundary composition.** Each open boundary with inflow this step sets its source's
   concentration to the prescribed value, or, when none is set, to the placement-weighted ambient value
   of the cells it enters (`InternalModeSolver::applyBoundaryComposition`).
3. **Source concentrations and loads** per cell (`SourceSet::inflowConcentration`,
   `SourceSet::scalarLoad`), and the ledger of what each source brings in or takes out.
4. **Advection** by `EulerianTransport::advect` on the reconciled fluxes, with the scheme of
   `InternalModeOptions.advectionScheme` (MUSCL with flux correction by default).
5. **Horizontal diffusion**, only when `horizontal_diffusivity_m2_s` is positive.
6. **Implicit vertical diffusion**, one tridiagonal solve per column.

Temperature then receives the surface heat (@ref fvq_quality_ref_ch4_thermal_column). Each species is
transported completely before the next; the operators are linear in the species, so the order between
species does not matter.

## 5.4 The conservative advection update {#fvq_transport}

### 5.4.1 Fluxes

The internal mode supplies, for the step:

- \f$F_{e,k}\f$, the volume flux (m³/s) through layer \f$k\f$ of horizontal edge \f$e\f$, positive from
  the edge's left face \f$\ell(e)\f$ toward its right face \f$r(e)\f$. Layer fluxes are reconciled so that
  they sum over the layers to the volume the external mode moved through the edge, averaged over its
  subcycle. Exterior edges carry no advective scalar flux.
- \f$F_{c,k} = w_{c,k} A_c\f$, the upward volume flux through interface \f$k\f$ of column \f$c\f$, where
  \f$w_{c,k}\f$ is the vertical flux per unit plan area (m/s) diagnosed from continuity and \f$A_c\f$ the
  plan area. The surface (\f$k = 0\f$) and bed (\f$k = L\f$) fluxes are zero: both are material surfaces.
- The old and new cell volumes \f$V_i^n\f$ and \f$V_i^{n+1}\f$, and the volumetric source \f$q_i\f$
  (m³/s) placed in each cell.

These satisfy the discrete continuity identity

\f[ V_i^{n+1} - V_i^{n} = -\Delta t\Bigl[\sum_{e \ni i} \sigma_{i,e} F_{e,k} + F_{c,k} - F_{c,k+1}\Bigr] + \Delta t\, q_i , \f]

where \f$\sigma_{i,e} = +1\f$ if cell \f$i\f$ is the left face of edge \f$e\f$ and \f$-1\f$ otherwise. The
identity holds by construction, because the vertical flux is diagnosed from exactly this balance.

### 5.4.2 The update

With mass fluxes \f$G = F\,C_{\mathrm{face}}\f$ the inventory update of cell \f$i = (c, k)\f$ is

\f[ C_i^{n+1} V_i^{n+1} = C_i^{n} V_i^{n} - \Delta t\Bigl[\sum_{e \ni i}\sigma_{i,e}\,G_{e,k} + G_{c,k} - G_{c,k+1}\Bigr] + \Delta t\,\Lambda_i , \f]

and \f$C_i^{n+1} = (C_i^{n+1} V_i^{n+1}) / V_i^{n+1}\f$; a cell with \f$V_i^{n+1} \le 0\f$ keeps its old
value. \f$\Lambda_i\f$ is the source load of Section 5.8. Every face flux appears with opposite signs
in its two cells, so the update conserves the total inventory exactly, up to the loads.

If every cell and every inflow carries the same concentration \f$C_0\f$, the update reduces to the
continuity identity multiplied by \f$C_0\f$, and the field stays exactly \f$C_0\f$ while the free surface
moves and the layers stretch. Preserving a uniform tracer is therefore a discriminating test of the
whole chain from the external mode to the transport fluxes, and it is the test the internal mode's
surface-flux residual protects.

## 5.5 First-order upwind

The low-order flux takes the donor cell's value:

\f[ G^{L}_{e,k} = F_{e,k}\,C^{n}_{\mathrm{donor}}, \quad \mathrm{donor} = \left\{\begin{array}{ll} \ell(e) & F_{e,k} \ge 0 \\ r(e) & F_{e,k} < 0 \end{array}\right. , \qquad G^{L}_{c,k} = F_{c,k}\,C^{n}_{\mathrm{donor}}, \quad \mathrm{donor} = \left\{\begin{array}{ll} (c,k) & F_{c,k} \ge 0 \\ (c,k-1) & F_{c,k} < 0 \end{array}\right. . \f]

The upwind solution \f$C^L\f$ is a convex combination of the old values of a cell and its upstream
neighbors when the volume leaving the cell in the step does not exceed its old volume,
\f$\Delta t\,(\mathrm{outflow}_i) \le V_i^{n}\f$; it is then bounded and positive. It is also strongly
diffusive: it smears a thermocline, and a smeared thermocline weakens the density gradient that
drives the flow. The design note in `include/fvqual/transport/euleriantransport.h` records that, during
development, upwind transport made an internal seiche period run 19 % long and a lock-exchange front
19 % slow. Upwind is selected with
`FVQ_ADVECTION_UPWIND` in the C API or, in a composition, by setting
`conditional_species_derivatives` to 1 (@ref fvq_quality_ref_ch10_derivatives); otherwise
compositions run MUSCL with flux correction.

## 5.6 Second-order reconstruction (MUSCL)

The high-order flux reconstructs the donor's value at the face from a limited linear profile in the
donor cell, a MUSCL reconstruction in the sense of van Leer (1979) (`EulerianTransport::computeGradients`,
`EulerianTransport::computeHighOrderFluxes`).

### 5.6.1 Horizontal gradient

In each cell the horizontal gradient \f$\mathbf{g}_i = (g_x, g_y)\f$ minimizes the weighted
least-squares misfit to the face neighbors \f$j\f$ in the same layer,

\f[ \min_{\mathbf g} \sum_j \omega_j\bigl(\mathbf g\cdot\Delta\mathbf x_{ij} - (C_j - C_i)\bigr)^2, \qquad \omega_j = \vert\Delta\mathbf x_{ij}\vert^{-2} , \f]

with \f$\Delta\mathbf x_{ij}\f$ the vector between face centroids. The 2 × 2 normal equations are solved
when their determinant exceeds 10⁻³⁰. A degenerate stencil (a one-dimensional row of faces) keeps
only the streamwise component, \f$g_x = \sum\omega\,\Delta x\,\Delta C / \sum\omega\,\Delta x^2\f$.

### 5.6.2 Barth–Jespersen limiter

The gradient is scaled so that no face value leaves the range of the cell and its neighbors
(Barth and Jespersen, 1989):

\f[ \phi_i = \min\!\Bigl(1,\ \min_{\mathrm{faces\ } f}\ \psi_f\Bigr), \qquad \psi_f = \left\{\begin{array}{ll} (C_i^{\max} - C_i)/\Delta_f & \Delta_f > 10^{-30} \\ (C_i^{\min} - C_i)/\Delta_f & \Delta_f < -10^{-30} \\ \mathrm{(no\ constraint)} & \mathrm{otherwise} \end{array}\right., \qquad \Delta_f = \mathbf g_i \cdot (\mathbf x_f - \mathbf x_i) , \f]

where \f$\mathbf x_f\f$ is the edge midpoint and \f$C_i^{\max}, C_i^{\min}\f$ are the extremes over the cell
and its face neighbors; \f$\phi_i\f$ is clamped to [0, 1]. Limiting here keeps the antidiffusive flux
small enough that the flux corrector of Section 5.7 rarely clips, which preserves second order in
smooth regions; the corrector guarantees boundedness regardless.

### 5.6.3 Vertical slope

In interior layers (\f$0 < k < L-1\f$) the vertical slope is the minmod of the one-sided slopes in
elevation,

\f[ s_i = \mathrm{minmod}\!\left(\frac{C_{k-1} - C_k}{z_{k-1} - z_k},\ \frac{C_k - C_{k+1}}{z_k - z_{k+1}}\right), \qquad \mathrm{minmod}(a,b) = \left\{\begin{array}{ll} 0 & ab \le 0 \\ a & \vert a\vert < \vert b\vert \\ b & \mathrm{otherwise} \end{array}\right. , \f]

with \f$z_k\f$ the elevation of the center of layer \f$k\f$. The surface and bed layers have zero slope,
so the reconstruction is first order next to the free surface and the bed.

### 5.6.4 Face values

\f[ G^{H}_{e,k} = F_{e,k}\bigl(C_d + \phi_d\,\mathbf g_d\cdot(\mathbf x_e - \mathbf x_d)\bigr), \qquad G^{H}_{c,k} = F_{c,k}\bigl(C_d + s_d\,(z_{\mathrm{int},k} - z_d)\bigr) , \f]

where \f$d\f$ is the donor cell, \f$\mathbf x_e\f$ the edge midpoint and \f$z_{\mathrm{int},k}\f$ the elevation
of interface \f$k\f$.

## 5.7 Flux-corrected transport

Zalesak's (1979) flux-corrected transport blends the two fluxes face by face
(`EulerianTransport::limitAntidiffusiveFluxes`):

1. Compute the upwind solution \f$C^L\f$ (Section 5.5) with the loads.
2. Form the antidiffusive fluxes \f$A = G^H - G^L\f$ on every edge layer and interior interface.
3. For each cell, the admissible bounds are the extremes of the old **and** low-order values of the
   cell, its face neighbors in the same layer and the cells directly above and below:
   \f$C_i^{\max} = \max(C^n, C^L)\f$ and \f$C_i^{\min} = \min(C^n, C^L)\f$ over that stencil.
4. For each cell, the total antidiffusive flux entering, \f$P_i^{+}\f$, and leaving, \f$P_i^{-}\f$, and
   the room available,

   \f[ Q_i^{+} = \frac{(C_i^{\max} - C_i^{L})\,V_i^{n+1}}{\Delta t}, \qquad Q_i^{-} = \frac{(C_i^{L} - C_i^{\min})\,V_i^{n+1}}{\Delta t}, \qquad R_i^{\pm} = \left\{\begin{array}{ll} \min\!\bigl(1, \max(0,Q_i^{\pm})/P_i^{\pm}\bigr) & P_i^{\pm} > 0 \\ 1 & \mathrm{otherwise} \end{array}\right. . \f]

5. Scale each face's antidiffusive flux by the tighter budget of its two cells: for a flux leaving
   cell \f$a\f$ and entering cell \f$b\f$, \f$A \leftarrow A\,\min(R_a^{-}, R_b^{+})\f$.
6. Apply the scaled correction to the low-order solution at the new volumes,
   \f$C_i^{n+1} = C_i^{L} - (\Delta t/V_i^{n+1})\sum \mathrm{(outward\ scaled\ } A)\f$. A cell with
   \f$V_i^{n+1} \le 0\f$ keeps \f$C_i^L\f$.

Because each scaled correction enters two cells with opposite signs, the correction moves mass
without creating any, and the result lies within the bounds of the surrounding low-order and old
solution: a positive field stays positive. `lastAdmittedFraction()` reports the mean
scale over the faces that carried a correction, 1 where the solution is smooth and falling toward 0 at
fronts; it is 0 for upwind.

The square pulse below was translated 500 m at constant velocity by both schemes; both conserve mass,
and the upwind pulse spreads much farther.

@image html fvq_transport.svg "Translated square pulse at the final benchmark time. Concentration is dimensionless. Both schemes conserve mass, while the upwind pulse spreads farther." width=740px

## 5.8 Inflows, withdrawals, transfers and boundaries

Every point inflow or withdrawal in FVQual is a **source** with a discharge \f$q_s\f$ (m³/s, positive
in), a column, and placement weights \f$\pi_{s,k}\f$ over the layers of that column that sum to one
(uniform, surface, bed, at an elevation, density-matched, or selective withdrawal; recomputed every
step against the current density, see the @ref fvq_hydrodynamics_reference_manual). Each source has an
origin: an operations source, a structure, an open boundary, a coupled (recorded or live) inflow, or
one half of an internal transfer.

The load of species \f$s\f$ into cell \f$i = (c, k)\f$ is

\f[ \Lambda_i = \sum_{\mathrm{sources\ in\ } c} q_s\,\pi_{s,k}\;\times\left\{\begin{array}{ll} C_s^{\mathrm{in}} & q_s > 0 \\ C_i^{n} & q_s \le 0 \end{array}\right. , \f]

evaluated before advection. Inflow brings its own composition; outflow leaves at the cell's own
value, which leaves the concentration unchanged while the volume falls. Withdrawing water without its
load would concentrate what remains, which would look exactly like a source that is not there. The
load is gross: two collocated sources whose discharges cancel still exchange mass.

What a source carries:

| Origin | Concentration it brings | Temperature it brings |
| --- | --- | --- |
| Operations source or structure | `concentrations` (species/value object in registered units; species not listed carry 0) | `temperature_c`, required for water that enters |
| Scheduled source values | the `schedule` record's `concentrations`, `temperature_c` | same |
| Open boundary, inflowing | `concentrations` / `temperature_c` if given, else the placement-weighted ambient value of the receiving cells | same rule |
| Open boundary, outflowing | ambient (it is a withdrawal, placed uniformly over the column) | ambient |
| Coupled inflow | \f$m_s / V_{\mathrm{in}}\f$ from the transferred mass (kg) and volume, for species declared in kg/m³ | \f$E/(\rho_0 c_p V_{\mathrm{in}})\f$ from the transferred heat |
| Internal transfer outfall | the placement-weighted mean its intake draws | same |

`SourceSet::inflowConcentration` combines several inflows meeting in one cell by discharge weighting,
so the cell receives the mixture their flows imply. Concentrations given in operations must be finite
and nonnegative and name transported species (`unregistered concentration: <id>`,
`inflow concentrations must be transported species`, `concentrations must be finite and nonnegative`).

## 5.9 Horizontal diffusion

With \f$K_h\f$ = `horizontal_diffusivity_m2_s` > 0 (default 0, which skips the operator), each species
is diffused along each sigma layer by an explicit, subcycled, conservative operator
(`InternalModeSolver::applyHorizontalDiffusion`, `src/hydro/horizontaldiffusion.cpp`).

The two-point conductance of interior edge \f$e\f$ between cells \f$a\f$ and \f$b\f$ of the same layer is

\f[ \kappa_e = K_h\,L_e\,\frac{h_a + h_b}{2}\,\frac{1}{d_e} \quad (\mathrm{m^3/s}) , \f]

with \f$L_e\f$ the edge length and \f$d_e\f$ the normal distance between the face centroids. The step is
divided into substeps of length \f$\delta t = \min\bigl(\Delta t,\ 0.45\,\min_a V_a / \sum_e\kappa_e\bigr)\f$,
at which the low-order update is a convex average; the subcycling also protects a caller who invokes
`step()` directly with a long step. Each substep:

1. Takes a weighted least-squares gradient in each cell with weights \f$\vert\Delta\mathbf x\vert^{-2}\f$
   over face neighbors; each closed edge adds a row along its outward normal with zero difference and
   unit weight, which imposes zero normal gradient there. A determinant below
   \f$10^{-12}(S_{xx}+S_{yy})^2\f$ falls back to the diagonal estimate.
2. Forms the low-order (two-point) update
   \f$C_a^{L} = C_a + (\delta t/V_a)\sum_e \kappa_e (C_b - C_a)\f$.
3. Forms the non-orthogonal correction for each face,
   \f$A_{ab} = -\delta t\,\kappa_e\,\frac{1}{2}(\mathbf g_a + \mathbf g_b)\cdot(\Delta\mathbf x_{ab} - \mathbf n_e d_e)\f$,
   the flux along the part of the centroid offset that is not normal to the edge. On an orthogonal
   mesh it vanishes.
4. Limits the correction as an equal-and-opposite transfer, by the same budget logic as Section 5.7,
   with bounds from the old values of the cell and its face neighbors:
   \f$R_a^{+} = \mathrm{clamp}\bigl((C_a^{\max} - C_a^L)V_a/P_a^{+}, 0, 1\bigr)\f$ and so on, and
   \f$C_a = C_a^L + (1/V_a)\sum_b \min(R^{\pm}_a, R^{\mp}_b)\,A_{ab}\f$. Clipping concentrations
   afterwards would have destroyed conservation.

A homogeneous field has zero flux even on an oblique mesh, because both the two-point and the
corrected flux depend only on differences. The operator diffuses along sigma surfaces: over sloping
bathymetry those surfaces cross depths, so the operator also mixes vertically between depths and,
in stratified water, across density surfaces. Use small \f$K_h\f$ over steep slopes. The same
diffusivity applies to every species, temperature included.

## 5.10 Vertical diffusion

Vertical diffusion is implicit (backward Euler), one tridiagonal system per column, using the vertical
eddy diffusivity \f$K_{z,k}\f$ at each interior interface computed by the hydrodynamics at the start of
the step. For layer \f$k\f$ of a column, with \f$\Delta z_k = \frac{1}{2}(h_{k-1}+h_k)\f$ (floored at
10⁻¹² m),

\f[ a_k = -\frac{\Delta t\,K_{z,k}\,A_k}{V_k\,\Delta z_k}, \qquad c_k = -\frac{\Delta t\,K_{z,k+1}\,A_{k+1}}{V_k\,\Delta z_{k+1}}, \qquad b_k = 1 - a_k - c_k, \qquad a_k C_{k-1} + b_k C_k + c_k C_{k+1} = C_k^{*} , \f]

where \f$C^{*}\f$ is the value after advection and horizontal diffusion, \f$a_0 = 0\f$ and
\f$c_{L-1} = 0\f$ (no flux at the surface or bed). On a prismatic column \f$A_k/V_k = 1/h_k\f$ (thickness
floored at 10⁻¹² m); with hypsography the actual interface areas and unequal cell volumes are used.
Because \f$V_k a_k = V_{k-1} c_{k-1}\f$, the system conserves \f$\sum V_k C_k\f$ exactly; its matrix is
diagonally dominant with nonpositive off-diagonals, so it is solved by the Thomas algorithm without
pivoting, the solution is bounded by the old extremes, and there is no time-step restriction. Each
thread assembles its systems in its own scratch slice.

## 5.11 Time-step limits that bound transport

Transport has no subcycle of its own (except horizontal diffusion): it takes the internal step. The
internal step `InternalModeSolver::stableTimeStep` is the smallest of

- the horizontal Courant limit \f$\mathrm{CFL}\cdot \Delta x_{\min} / u_{\max}\f$, with \f$\Delta x_{\min}\f$ the
  smallest centroid spacing and \f$u_{\max}\f$ the largest of the current speeds and the internal-wave speed
  \f$\sqrt{g' H}\f$ from the domain's density range;
- the vertical Courant limit \f$\mathrm{CFL}\cdot h_i / \vert w\vert\f$ in every cell, with the vertical
  flux converted to the true crossing speed at each interface by \f$A_c/A_k\f$ (under hypsography
  near-bed interfaces can be a small fraction of the plan area);
- the gross-withdrawal limit \f$\mathrm{CFL}\cdot V_i / W_i\f$, where \f$W_i = \sum_{q_s<0} (-q_s)\pi_{s,k}\f$
  is the total withdrawal from cell \f$i\f$; a net-zero pair of sources can still flush a cell's whole
  inventory, and this limit is never raised to the hydrodynamic floor;
- `maximum_time_step_s` (default 300 s) and the time to the next schedule knot,

with \f$\mathrm{CFL}\f$ = `InternalModeOptions.cflNumber` (default 0.5, C API only) and a floor of
`minTimeStep` (10⁻³ s) on the hydrodynamic part. When a structure or an open boundary is present, the
step keeps a rollback checkpoint; if the withdrawal actually realized over the external subcycle
exceeds the opening estimate, the step is undone and retaken in shorter steps.

These limits are designed to keep the upwind update convex (Section 5.5); they do not test the convexity
condition cell by cell.

## 5.12 Mass accounting {#fvq_quality_ch5_mass_accounting}

The process ledger (`ProcessBudget`) accumulates since initialization, for every species:

- `initialScalar`: \f$\sum_i C_i V_i\f$ at initialization (for a benthic species, \f$\sum_c C_{c,L-1} A_c\f$);
- per origin \f$o\f$ (source, structure, boundary, coupled, transfer), `scalarIn` and `scalarOut`:
  each step, every source adds \f$\vert q_s\vert\,\Delta t\f$ times its inflow concentration (when
  \f$q_s > 0\f$) or times the placement-weighted mean of the pre-advection field (when \f$q_s \le 0\f$) —
  positive magnitudes in both directions;
- `settling`, `reactions`: the change of the species' total across the settling and reaction
  operators;
- for temperature, the six surface terms of Chapter 2 in joules.

The residual

\f[ R_s = M_s - M_s^{0} - \sum_o\bigl(M^{\mathrm{in}}_{s,o} - M^{\mathrm{out}}_{s,o}\bigr) - M_{s,\mathrm{settling}} - M_{s,\mathrm{reaction}} - \frac{\delta_{s,T}}{\rho_0 c_p}\sum_j Q_j \f]

(`InternalModeSolver::scalarBudgetResidual`) is zero to round-off when every operator conserves as
designed, and the water residual (`InternalModeSolver::waterBudgetResidual`) likewise for volume. The
component publishes the ledger as `budget_<id>_initial`, `_residual`, `_settling`, `_reaction`,
`_<origin>_in`, `_<origin>_out` (temperature as `budget_heat_*`, water as `budget_water_*`), scaled to
kilograms by the declared units: kg/m³ and kg/m² by 1; mg/L, g/m³ and g/m² by 10⁻³; µg/L (`ug/L`) and
mg/m³ by 10⁻⁶; any other unit unscaled, labeled "dimensions undeclared". Species in recognized
concentration units also publish `inventory_<id>` in kg. Paired internal transfers appear on both
sides and cancel in the total; check the gross values even when their difference is small.

Inventories are volume weighted. Summing cell concentrations instead would give small cells
disproportionate weight; read `inventory_<id>` for totals and the cell items for concentrations.

## 5.13 Numerical safeguards

- A cell whose new volume is not positive keeps its previous (or low-order) value instead of dividing
  by zero; the internal mode does not let columns dry, so this does not occur in a valid run.
- Least-squares determinants below 10⁻³⁰ (advection) or \f$10^{-12}(S_{xx}+S_{yy})^2\f$ (diffusion) fall
  back to one-dimensional or diagonal gradients.
- The flux corrector's \f$R^{\pm}\f$ are clamped to [0, 1] and default to 1 when no correction enters or
  leaves.
- Vertical spacing and prism thickness are floored at 10⁻¹² m in the tridiagonal coefficients.
- The horizontal-diffusion substep is bounded by \f$0.45\,V/\sum\kappa\f$.

## 5.14 Assumptions and limitations

- **No lateral scalar flux through exterior edges.** Open boundaries enter as column sources.
- **First-order reconstruction in the surface and bed layers** and Barth–Jespersen limiting over face
  neighbors only.
- **Horizontal diffusion along sigma layers**, with one constant \f$K_h\f$ for all species and
  directions (Section 5.9).
- **One \f$K_z\f$ for every species**, including temperature; there is no molecular or species-specific
  diffusivity.
- **No dry cells.** Every column must stay wet.
- **Convexity of the upwind step** is ensured by the time-step limits, not checked per cell.
- **Sources without stated concentrations** carry zero of every species.

## 5.15 Verification

| Test | What it shows |
| --- | --- |
| `EulerianTransport.UniformFieldIsPreservedExactly` (`tests/test_transport.cpp`) | A uniform field of 7.25 stays 7.25 to 10⁻¹² under a divergence-free circulation |
| `EulerianTransport.MassIsConservedByBothSchemes` | Total mass to 10⁻¹² relative under upwind and MUSCL–FCT |
| `EulerianTransport.SharpFrontStaysBounded` | A step front stays in [0, 1] to 10⁻¹² |
| `EulerianTransport.MusclIsMoreAccurateThanUpwind` | After a 20-cell translation of a square pulse, MUSCL–FCT's integrated error is less than half upwind's |
| `EulerianTransport.VerticalTransportIsAlsoBoundedAndConservative` | A circulation carries a band through the layers bounded and conservative |
| `EulerianTransport.FluxCorrectionStaysOutOfTheWayInSmoothFlow` | The admitted fraction exceeds 0.9 in a smooth field |
| `EulerianTransport.AdmittedFluxAuditClosesEachCellWithoutChangingSolution` | The audit of admitted amounts closes each cell and does not alter the result |
| `InternalMode.UniformTracerStaysUniformUnderForcing`, `InternalMode.TracerMassIsConserved` (`tests/test_internalmode.cpp`) | Through the mode-split solver, a wind-driven stratified basin keeps a uniform tracer at 3.0 to 10⁻⁹ while the surface moves, and tracer mass is conserved |
| `MeshQualification.SmoothAdvectionConvergesAndImprovesOnUpwindAcrossCellTypes` (`tests/test_meshqualification.cpp`) | On triangle, quadrilateral and mixed meshes, mass to 10⁻¹⁰, MUSCL below upwind, error falling by at least 15 % per refinement |
| `MeshQualification.DiffusionPreservesBoundsAndReplaysAfterLargeStep`, `MeshQualification.ProductionHorizontalDiffusionConvergesOnTriQuadFamilies` | Horizontal diffusion bounded in [0, 1] and conserving mass to 10⁻¹⁰ on four mesh families, the run repeating bit for bit after a checkpoint restore, and the error against the analytic solution falling by at least 20 % per refinement to below 2 × 10⁻⁴ |
| `MeshQualification.CorpusClosesGeometryAndConservesStillWaterAndUniformTracer`, `MeshQualification.MixedSkewedAndGradedCirculationIsBoundedAndConservative` | Uniform tracer and boundedness over a mesh corpus including skewed and graded cells |
| `BoundaryTransport.*` (`tests/test_boundarytransport.cpp`) | An ambient boundary leaves a uniform field alone; a prescribed inflow delivers the mass its flux implies; with no outlet the budget closes exactly; a dense inflow plunges |
| `GrossTurnover.*` (`tests/test_grossturnover.cpp`) | A net-zero first step stays positive and converges to the tank solution; summed sinks bind the step below the hydrodynamic floor; boundary withdrawal retries without counting rejected water |
| `Hypsography.VerticalDiffusionUsesInterfaceAreaAndUnequalCellVolumes` (`tests/test_hypsography.cpp`) | The vertical solve with interface areas: tracer 0 over 3 becomes 0.36 over 2.28 with 240 conserved |
| `ReservoirOperations.StructuresGroupsBoundariesAndInternalTransfersHaveSeparateBudgets` (`tests/test_operations.cpp`) | Separate water and tracer ledgers per origin; transfer in equals transfer out; tracer residual below 10⁻¹⁰ |
| Transport-schemes scenario, `verification/scenarios.cpp` | The square pulse of the figure, translated 500 m, against its exact solution |

## 5.16 Source map

| Step | File | Function |
| --- | --- | --- |
| Species loop, loads, diffusion, ledger | `src/hydro/internalmode.cpp` | `InternalModeSolver::transportScalars` |
| Upwind fluxes | `src/transport/euleriantransport.cpp` | `EulerianTransport::computeLowOrderFluxes` |
| Gradients and limiters | `src/transport/euleriantransport.cpp` | `EulerianTransport::computeGradients` |
| High-order fluxes | `src/transport/euleriantransport.cpp` | `EulerianTransport::computeHighOrderFluxes` |
| Inventory update | `src/transport/euleriantransport.cpp` | `EulerianTransport::applyDivergence` |
| Flux correction and its application | `src/transport/euleriantransport.cpp` | `EulerianTransport::limitAntidiffusiveFluxes`, `EulerianTransport::advect` |
| Source concentrations and loads | `src/forcing/sources.cpp` | `SourceSet::inflowConcentration`, `SourceSet::scalarLoad`, `SourceSet::weightedMean` |
| Transfers and boundaries | `src/forcing/transfers.cpp`, `src/hydro/internalmode.cpp` | `TransferSet::carry`, `InternalModeSolver::applyBoundaryComposition`, `InternalModeSolver::refreshBoundarySources` |
| Coupled inflows | `src/coupling/intervaltransfer.cpp` | `IntervalTransferReceiver::apply` |
| Horizontal diffusion | `src/hydro/horizontaldiffusion.cpp` | `InternalModeSolver::applyHorizontalDiffusion` |
| Time-step limits | `src/hydro/internalmode.cpp`, `src/forcing/sources.cpp` | `InternalModeSolver::stableTimeStep`, `SourceSet::withdrawalTimeStep` |
| Ledger values | `src/forcing/operationsconfiguration.cpp` | `processBudgetValues` |
