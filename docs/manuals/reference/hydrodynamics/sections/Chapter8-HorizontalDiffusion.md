@page fvq_hydro_ref_ch8_horizontal_diffusion Chapter 8: Horizontal Diffusion and Viscosity

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

FVQual has two horizontal mixing terms with constant coefficients: a horizontal diffusivity
\f$K_h\f$ for every transported scalar and a horizontal viscosity \f$\nu_h\f$ for the
three-dimensional velocity. Both are zero by default. Both use one substepped operator with a
correction for non-orthogonal meshes; for scalars it is also limited, so it stays conservative and
bounded. This chapter documents both.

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
the composition key `horizontal_viscosity_m2_s`), `advanceMomentum` applies the operator of §8.2 to the predicted velocities
\f$u^*\f$ and \f$v^*\f$ of (5-9), each on its own, after the explicit predictor and before the
implicit vertical solve. It uses the start-of-step volumes and thicknesses, as the predictor does,
and \f$\nu_h\f$ in place of \f$K_h\f$:

| | | | |
|---|---|---|---|
| \f[G^{\nu}_{e,k} = \frac{\nu_h\, L_e\, \bar h_{e,k}}{\delta_e}, \qquad \Delta t_\nu = \min\left( \Delta t,\ 0.45 \min_{a,k} \frac{V_{a,k}}{\sum_{e \in a} G^{\nu}_{e,k}} \right)\f] | Viscous conductance (m³/s) and substep | (8-7) | |

with steps 1 to 3 of §8.2 on each component and no step 4: every \f$\lambda_e = 1\f$ in (8-6).
Limiting each component on its own would make the result depend on the orientation of the axes,
while the correction (8-4) is linear and the same for both components, so the unlimited operator is
rotation-invariant. Boundary edges contribute nothing, which is a free-slip wall.

Substepping keeps each two-point update a convex average whatever the step: inside the predictor, a
checkerboard grew by \f$\vert 1 - 2\lambda \vert\f$ a step once
\f$\lambda = \Delta t \sum_e G^{\nu}_{e,k} / V_{i,k}\f$ passed 1, and the internal step has no
viscous limit. The normal distance and the correction make the viscous flux of a linear velocity
field \f$\nu_h L_e \bar h_{e,k}\, \mathbf{g} \cdot \mathbf{n}_e\f$, so it sums to zero around an
interior cell on any conforming mesh; the centroid distance used before gave
\f$\mathbf{g} \cdot \hat{\mathbf{d}}_e\f$ instead, an error that refining a skewed mesh does not
remove.

Two properties follow from the mode splitting: the external mode has no horizontal viscosity, and
the mode adjustment replaces the depth mean of the three-dimensional velocity, so \f$\nu_h\f$
diffuses only the departure from the depth mean, never the depth-averaged flow.

**Example.** With 10 m cells, 2 m layers and \f$\nu_h = 1\f$ m²/s, \f$\Delta t_\nu\f$ is 11.25 s, as for
the scalar example of §8.2, so a 300 s internal step takes 27 substeps for each component.

## 8.4 Assumptions and limitations

- Constant coefficients: there is no Smagorinsky or grid-scale-dependent viscosity or diffusivity.
- Mixing runs along layers, not along horizontal surfaces, which over steep bathymetry mixes water
  of different elevations.
- No mixing crosses open boundaries.
- The momentum correction is unlimited (§8.3): bounded on the meshes tested, but not guaranteed
  dissipative on a strongly skewed one.
- The scalar limiter keeps the substep within local bounds; on a strongly skewed mesh it can remove
  part of the correction, leaving some of the two-point error.

## 8.5 Verification

| Test | What it shows |
|---|---|
| `MeshQualification.ProductionHorizontalDiffusionConvergesOnTriQuadFamilies` | A decaying cosine mode \f$1 + 0.25\cos(\pi x)\cos(\pi y)e^{-2\pi^2 K_h t}\f$ on quad, triangle and mixed meshes at 8, 16 and 32 cells: the area-weighted L2 error falls below 0.8× per refinement and ends below \f$2\times10^{-4}\f$; mass is conserved to \f$10^{-10}\f$ |
| `MeshQualification.DiffusionPreservesBoundsAndReplaysAfterLargeStep` | A step profile on triangle, mixed, graded and skewed meshes stays within [0, 1] to \f$10^{-12}\f$ over a step much larger than (8-2), conserves mass to \f$10^{-10}\f$, and replays bitwise from a checkpoint |
| `MeshQualification.MixedSkewedAndGradedCirculationIsBoundedAndConservative` | Bounds and conservation with circulation on skewed and graded meshes |
| `MeshQualification.HorizontalViscosityConvergesOnTriQuadFamilies` | The momentum twin of the first row: a two-layer shear mode of amplitude \f$10^{-6}\f$ m/s decaying at \f$\nu_h = 0.02\f$ m²/s, error below 0.8× per refinement and below \f$8\times10^{-4}\f$ relative at 32 cells (measured ratios about 0.25 on every family; the two-point form on the centroid distance stalled at 0.85–1.0 on triangles and mixed cells) |
| `MeshQualification.HorizontalViscosityIsBoundedAtLargeSteps` | A checkerboard at \f$\lambda = 10\f$ on quads stays within its initial amplitude and loses energy every step; the energy also falls on skewed and graded meshes |
| `MeshQualification.ALinearShearFeelsNoHorizontalViscosityInTheInterior` | On a skewed mesh, a linear shear two rings in from the walls changes by less than \f$10^{-16}\f$ m/s against an inviscid run (\f$10^{-11}\f$ with the two-point form) |

## 8.6 Source map

| Step | File | Function |
|---|---|---|
| Scalar horizontal diffusion | [horizontaldiffusion.cpp](../../../../../src/hydro/horizontaldiffusion.cpp) | `InternalModeSolver::applyHorizontalDiffusion` |
| Where it runs | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::transportScalars` |
| Momentum viscosity, the same operator | [horizontaldiffusion.cpp](../../../../../src/hydro/horizontaldiffusion.cpp) | `InternalModeSolver::applyHorizontalDiffusion` |
| Where it runs | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::advanceMomentum` |
| Composition key | [fvqualcomponent.cpp](../../../../../src/component/fvqualcomponent.cpp) | `FVQualComponent::readReservoirArguments` |
