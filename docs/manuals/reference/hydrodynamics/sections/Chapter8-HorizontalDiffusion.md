@page fvq_hydro_ref_ch8_horizontal_diffusion Chapter 8: Horizontal Diffusion and Viscosity

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

FVQual has two horizontal mixing terms with constant coefficients: a horizontal diffusivity
\f$K_h\f$ for every transported scalar and a horizontal viscosity \f$\nu_h\f$ for the
three-dimensional velocity. Both are zero by default. The scalar term is a conservative, bounded,
substepped operator with a correction for non-orthogonal meshes; the momentum term is a plain
explicit two-point exchange. This chapter documents both.

## 8.1 Scope

Horizontal mixing in a reservoir model stands for the lateral exchange by eddies the mesh does not
resolve. FVQual applies it layer by layer, between cells of the same layer index in adjacent
columns, through the vertical faces of Chapter 3, whose area is \f$L_e \bar h_{e,k}\f$ with
\f$\bar h_{e,k} = (\Delta z_{L,k} + \Delta z_{R,k})/2\f$. Because the layers follow the terrain,
"the same layer" in adjacent columns lies at different elevations over a sloping bed; the operators
do not rotate the mixing onto horizontal surfaces. No mixing crosses a boundary edge, open or closed.

## 8.2 Scalar horizontal diffusion {#fvq_hydro_ch8_scalar}

`InternalModeSolver::applyHorizontalDiffusion` runs inside the scalar transport of each step
(§1.4 stage 20), for every transported species including temperature, after advection and before
the implicit vertical diffusion, and only when \f$K_h > 0\f$. It works on the new cell volumes
\f$V_{i,k}\f$.

**Conductance and substeps.** For layer \f$k\f$ of interior edge \f$e\f$ between columns \f$a\f$ and
\f$b\f$, with \f$\delta_e\f$ the normal distance (3-4):

| | | | |
|---|---|---|---|
| \f[G_{e,k} = \frac{K_h\, L_e\, \bar h_{e,k}}{\delta_e}\f] | Two-point conductance (m³/s) | (8-1) | |
| \f[\Delta t_d = \min\left( \Delta t,\ 0.45 \min_{a,k} \frac{V_{a,k}}{\sum_{e \in a} G_{e,k}} \right)\f] | Diffusion substep | (8-2) | |

The step \f$\Delta t\f$ is covered by substeps of \f$\Delta t_d\f$ (the last trimmed), so the operator
is bounded for any caller of `step`, not only for the adaptive `advance` path. Each substep, starting
from the values \f$c^0\f$:

**Step 1. Gradients.** A weighted least-squares gradient \f$\mathbf{g}_a\f$ in every cell (§3.5), with
boundary edges contributing a homogeneous Neumann condition.

**Step 2. Low-order update.** The two-point exchange, a convex average at the substep limit:

| | | | |
|---|---|---|---|
| \f[c^{L}_{a,k} = c^0_{a,k} + \frac{\Delta t_d}{V_{a,k}} \sum_{e \in a} G_{e,k} \left( c^0_{b,k} - c^0_{a,k} \right)\f] | Low-order diffusion | (8-3) | |

**Step 3. Non-orthogonal correction.** The two-point flux is exact only when the line between the
centroids is normal to the edge. The part of that line along the edge,
\f$\mathbf{t}_e = (\mathbf{x}_{c,b} - \mathbf{x}_{c,a}) - \chi_{a,e}\, \delta_e\, \mathbf{n}_e\f$,
is corrected with the mean gradient of the two cells:

| | | | |
|---|---|---|---|
| \f[F^{c}_{a \leftarrow b} = -\Delta t_d\, G_{e,k}\, \frac{\mathbf{g}_a + \mathbf{g}_b}{2} \cdot \mathbf{t}_e\f] | Correction transfer into \f$a\f$ (kg, or °C·m³) | (8-4) | |

\f$F^c_{b \leftarrow a} = -F^c_{a \leftarrow b}\f$, so the correction is an equal and opposite
transfer. With it, a linear field diffuses exactly on a conforming mesh.

**Step 4. Limiting.** The correction can overshoot, so it is limited as a transfer rather than by
clipping concentrations, which would destroy conservation. With \f$P^{\pm}_a\f$ the sums of the
positive and negative corrections into cell \f$a\f$, and \f$c^{\max}_a, c^{\min}_a\f$ the extremes
of \f$c^0\f$ over the cell and its neighbors in the layer:

| | | | |
|---|---|---|---|
| \f[R^{+}_a = \min\left( 1,\ \max\left( 0,\ \frac{(c^{\max}_a - c^L_a) V_a}{P^+_a} \right) \right), \qquad R^{-}_a = \min\left( 1,\ \max\left( 0,\ \frac{(c^L_a - c^{\min}_a) V_a}{P^-_a} \right) \right)\f] | Ratios after Zalesak (1979) (1 when \f$P^{\pm} = 0\f$) | (8-5) | |
| \f[c^{n+1}_a = c^L_a + \frac{1}{V_a} \sum_{e \in a} \lambda_e F^c_{a \leftarrow b}, \qquad \lambda_e = \left\{ \begin{array}{ll} \min(R^+_a, R^-_b) & F^c_{a \leftarrow b} > 0 \\ \min(R^-_a, R^+_b) & \mathrm{otherwise} \end{array} \right.\f] | Limited update | (8-6) | |

The same \f$\lambda_e\f$ applies on both sides of the edge, so the limited correction remains equal and
opposite. The result is conservative to round-off and stays within the local bounds of the
substep's starting field.

**Example.** On a uniform mesh of 100 m square cells with layers 2 m thick and
\f$K_h = 1\f$ m²/s, each edge has \f$G = 1 \times 100 \times 2 / 100 = 2\f$ m³/s and each cell
(\f$V = 2\times10^4\f$ m³) has \f$\sum G = 8\f$ m³/s, so \f$\Delta t_d = 0.45 \times 2\times10^4/8 = 1125\f$ s:
a 300 s internal step takes one substep. At 10 m cells the substep falls to 11.25 s and the same step
takes 27 substeps.

**Inputs and refusals.** \f$K_h\f$ is `horizontal_diffusivity_m2_s` in a composition (default 0) and
`horizontalDiffusivity` in `FVQ_Options`. A negative value is refused ("diffusivity must be
nonnegative and maximum time step must exceed the minimum"). The scalar and reactive derivative
traces require \f$K_h = 0\f$ ("scalar trace requires upwind, zero horizontal diffusion, …").

## 8.3 Horizontal momentum viscosity {#fvq_hydro_ch8_viscosity}

When \f$\nu_h > 0\f$ (`InternalModeOptions::horizontalViscosity`; `FVQ_Options::horizontalViscosity`;
no composition key), the explicit predictor (5-9) of the internal momentum adds, for every interior
edge of cell \f$(i, k)\f$ with \f$d_e > 0\f$:

| | | | |
|---|---|---|---|
| \f[\mathcal{D}^h_{i,k} = \sum_{e \in i} \frac{\nu_h\, L_e\, \bar h_{e,k}}{d_e} \left( u_{j,k} - u_{i,k} \right)\f] | Horizontal viscous exchange (m⁴/s²), divided by \f$V_{i,k}\f$ in (5-9) | (8-7) | |

and the same for \f$v\f$. \f$d_e\f$ is the Euclidean centroid distance, not the normal distance, and
there is no non-orthogonal correction, no limiter and no substepping. Boundary edges contribute
nothing, which is a free-slip wall. Two properties follow from the mode splitting: the external
mode has no horizontal viscosity, and the mode adjustment replaces the depth mean of the
three-dimensional velocity, so \f$\nu_h\f$ diffuses only the departure from the depth mean, never
the depth-averaged flow.

The explicit update is non-oscillatory only while
\f$\Delta t \sum_e \nu_h L_e \bar h_{e,k} / (d_e V_{i,k}) \le 1\f$ — on square cells of side
\f$\Delta x\f$, \f$\Delta t \le \Delta x^2 / (4\nu_h)\f$. **The internal time step does not include
this limit**, so choose \f$\nu_h\f$ with the largest step in mind: at \f$\Delta x = 10\f$ m and
\f$\Delta t_{\max} = 300\f$ s the bound is \f$\nu_h \le 0.083\f$ m²/s.

## 8.4 Assumptions and limitations

- Constant coefficients: there is no Smagorinsky or grid-scale-dependent viscosity or diffusivity.
- Mixing runs along layers, not along horizontal surfaces, which over steep bathymetry mixes water
  of different elevations.
- No mixing crosses open boundaries.
- The momentum viscosity is unlimited and not part of the time-step control (§8.3).
- The scalar limiter keeps the substep within local bounds; on a strongly skewed mesh it can remove
  part of the correction, leaving some of the two-point error.

## 8.5 Verification

| Test | What it shows |
|---|---|
| `MeshQualification.ProductionHorizontalDiffusionConvergesOnTriQuadFamilies` | A decaying cosine mode \f$1 + 0.25\cos(\pi x)\cos(\pi y)e^{-2\pi^2 K_h t}\f$ on quad, triangle and mixed meshes at 8, 16 and 32 cells: the area-weighted L2 error falls below 0.8× per refinement and ends below \f$2\times10^{-4}\f$; mass is conserved to \f$10^{-10}\f$ |
| `MeshQualification.DiffusionPreservesBoundsAndReplaysAfterLargeStep` | A step profile on triangle, mixed, graded and skewed meshes stays within [0, 1] to \f$10^{-12}\f$ over a step much larger than (8-2), conserves mass to \f$10^{-10}\f$, and replays bitwise from a checkpoint |
| `MeshQualification.MixedSkewedAndGradedCirculationIsBoundedAndConservative` | Bounds and conservation with circulation on skewed and graded meshes |

No test exercises a nonzero \f$\nu_h\f$.

## 8.6 Source map

| Step | File | Function |
|---|---|---|
| Scalar horizontal diffusion | [horizontaldiffusion.cpp](../../../../../src/hydro/horizontaldiffusion.cpp) | `InternalModeSolver::applyHorizontalDiffusion` |
| Where it runs | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::transportScalars` |
| Momentum viscosity | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::advanceMomentum` |
| Composition key | [fvqualcomponent.cpp](../../../../../src/component/fvqualcomponent.cpp) | `FVQualComponent::readReservoirArguments` |
