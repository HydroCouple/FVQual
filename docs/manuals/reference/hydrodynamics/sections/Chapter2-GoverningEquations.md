@page fvq_hydro_ref_ch2_governing_equations Chapter 2: Governing Equations and Sigma Coordinates

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

This chapter writes out the continuous equations FVQual discretizes, shows how the hydrostatic
pressure gradient is split between the two modes, derives the depth-integrated equations the
external mode solves, and defines the terrain-following sigma coordinate and the three ways its
interfaces can be distributed. The discrete forms are in Chapters 4 and 5.

## 2.1 Scope

The equations here are the ones the code is built on, written in Cartesian coordinates with
\f$x, y\f$ horizontal and \f$z\f$ positive upward. FVQual makes three approximations throughout:

- **Hydrostatic.** The vertical momentum equation reduces to a balance between the vertical pressure
  gradient and gravity. Vertical accelerations are neglected.
- **Boussinesq.** Density variations are retained only where they are multiplied by \f$g\f$. The
  reference density \f$\rho_0\f$ (`InternalModeOptions::referenceDensity`, default 1000 kg/m³)
  replaces \f$\rho\f$ in the inertia terms.
- **Uniform atmospheric pressure.** No horizontal gradient of atmospheric pressure enters the
  momentum equations. The meteorological pressure input is used only by the heat budget.

## 2.2 Three-dimensional equations

With \f$\mathbf{u} = (u, v)\f$ the horizontal velocity (m/s), \f$w\f$ the vertical velocity (m/s),
\f$\nabla_h = (\partial_x, \partial_y)\f$ the horizontal gradient, \f$p\f$ the pressure (Pa),
\f$\rho\f$ the density (kg/m³), \f$f\f$ the Coriolis parameter (1/s), \f$\nu\f$ the vertical eddy
viscosity (m²/s) and \f$\nu_h\f$ the horizontal eddy viscosity (m²/s):

| | | | |
|---|---|---|---|
| \f[\nabla_h \cdot \mathbf{u} + \frac{\partial w}{\partial z} = 0\f] | Continuity | (2-1) | |
| \f[\frac{\partial u}{\partial t} + \nabla_h \cdot (\mathbf{u} u) + \frac{\partial (w u)}{\partial z} - f v = -\frac{1}{\rho_0}\frac{\partial p}{\partial x} + \frac{\partial}{\partial z}\left(\nu \frac{\partial u}{\partial z}\right) + \nabla_h \cdot (\nu_h \nabla_h u)\f] | x momentum | (2-2) | |
| \f[\frac{\partial v}{\partial t} + \nabla_h \cdot (\mathbf{u} v) + \frac{\partial (w v)}{\partial z} + f u = -\frac{1}{\rho_0}\frac{\partial p}{\partial y} + \frac{\partial}{\partial z}\left(\nu \frac{\partial v}{\partial z}\right) + \nabla_h \cdot (\nu_h \nabla_h v)\f] | y momentum | (2-3) | |
| \f[\frac{\partial p}{\partial z} = -\rho g\f] | Hydrostatic balance | (2-4) | |
| \f[\rho = \rho(T, S)\f] | Equation of state (Chapter 6) | (2-5) | |

\f$T\f$ is temperature (°C) and \f$S\f$ salinity (kg/m³). Scalars obey advection–diffusion
equations of the same form, documented in the
@ref fvq_quality_reference_manual "Water Quality Reference Manual".

**Boundary conditions.** At the free surface \f$z = \eta\f$ the surface moves with the water
(kinematic condition) and the shear stress equals the wind stress \f$\vec{\tau}_s\f$ (Pa):

\f[
\rho_0 \nu \frac{\partial \mathbf{u}}{\partial z} = \vec{\tau}_s \qquad (z = \eta).
\f]

At the bed \f$z = b\f$ there is no flow through the bed and the shear stress is a quadratic drag:

\f[
\rho_0 \nu \frac{\partial \mathbf{u}}{\partial z} = \rho_0 C_b \Vert \mathbf{u}_b \Vert \mathbf{u}_b,
\qquad C_b = \frac{g\, n_M^2}{h_f^{1/3}} \qquad (z = b),
\f]

where \f$\mathbf{u}_b\f$ is the velocity of the bottom layer (m/s), \f$n_M\f$ is Manning's roughness
(s/m^(1/3), `manningN`, default 0.03, or the mesh package `roughness` per face),
\f$H = \eta - b\f$ is the column depth (m), and \f$h_f\f$ the friction depth: \f$H\f$, or with a
storage curve the conveyance depth of Chapter 9, the same depth the external friction uses. Lateral boundaries are reflective walls unless an open
boundary is configured (@ref fvq_hydro_ref_ch11_boundaries "Chapter 11"). Scalars have no flux
through the walls, the bed or the surface except where a source, a heat flux or a boundary supplies
one.

## 2.3 Splitting the pressure gradient {#fvq_hydro_ch2_pressure_split}

Integrating (2-4) from \f$z\f$ to the surface, with a uniform atmospheric pressure \f$p_a\f$,

| | | | |
|---|---|---|---|
| \f[p(x, y, z, t) = p_a + g \int_z^{\eta} \rho \, dz'\f] | Hydrostatic pressure | (2-6) | |

Write \f$\rho = \rho_0 + \rho'\f$, with \f$\rho'\f$ the density anomaly. Differentiating (2-6)
horizontally, using Leibniz's rule for the moving upper limit, and dividing by \f$\rho_0\f$ gives
the pressure acceleration in two parts:

| | | | |
|---|---|---|---|
| \f[-\frac{1}{\rho_0} \nabla_h p = -g \nabla_h \eta - \frac{g}{\rho_0} \nabla_h \mathcal{P}, \qquad \mathcal{P}(x, y, z, t) = \int_z^{\eta} \rho' \, dz'\f] | Barotropic and baroclinic parts | (2-7) | |

\f$\mathcal{P}\f$ is the density-anomaly integral above elevation \f$z\f$ (kg/m²). The first term,
the surface slope, is the same at every depth; FVQual computes it in the external mode, through the
\f$gH^2/2\f$ pressure flux of the shallow-water equations (Chapter 4). The second term varies with
depth and is computed by the internal mode's pressure closure (Chapter 5).

The integrand must be the anomaly \f$\rho'\f$, not the full density. Because
\f$\int_z^\eta \rho\, dz' = \rho_0 (\eta - z) + \mathcal{P}\f$, a closure that integrated
\f$\rho\f$ would put \f$-g \nabla_h \eta\f$ into the baroclinic term as well, and the external mode
would receive its own restoring force twice — the second copy held fixed for a whole internal step.
`PressureClosure.TiltedSurfaceOverHomogeneousWaterIsExactlyZero` pins this: homogeneous water at
\f$\rho_0\f$ under a tilted surface must give an exactly zero baroclinic acceleration. At a
realistic density the term \f$\nabla_h \mathcal{P}\f$ contains
\f$(\rho'(\eta)/\rho_0)\, g \nabla_h \eta\f$, the Boussinesq approximation's own residual; the same
test measures it to within 2% of that value and requires it to stay below \f$10^{-3}\f$ of the
barotropic term.

## 2.4 Depth-integrated equations {#fvq_hydro_ch2_depth_integrated}

Integrating (2-1) to (2-3) over the depth with the boundary conditions, and keeping only the terms
FVQual retains, gives the equations of the external mode. With \f$\bar{\mathbf{u}} = (\bar u, \bar v)\f$
the depth-averaged velocity (m/s) and \f$\mathcal{S}\f$ a volumetric source per unit plan area (m/s):

| | | | |
|---|---|---|---|
| \f[\frac{\partial H}{\partial t} + \nabla_h \cdot (H \bar{\mathbf{u}}) = \mathcal{S}\f] | Depth-integrated continuity | (2-8) | |
| \f[\frac{\partial (H\bar{\mathbf{u}})}{\partial t} + \nabla_h \cdot \left(H \bar{\mathbf{u}} \bar{\mathbf{u}} + \frac{1}{2} g H^2 \mathbf{I}\right) = -g H \nabla_h b - f\, \hat{\mathbf{k}} \times H\bar{\mathbf{u}} + \frac{\vec{\tau}_s}{\rho_0} - g n_M^2 \frac{\Vert \bar{\mathbf{u}} \Vert \bar{\mathbf{u}}}{H^{1/3}} + H \bar{\mathbf{a}}_{bc} + \mathcal{S}_{\mathrm{out}} \bar{\mathbf{u}}\f] | Depth-integrated momentum | (2-9) | |

\f$\mathbf{I}\f$ is the identity tensor and \f$\hat{\mathbf{k}}\f$ the upward unit vector, so
\f$-f\hat{\mathbf{k}} \times H\bar{\mathbf{u}} = (fH\bar v, -fH\bar u)\f$, the depth integral of the
Coriolis terms of (2-2) and (2-3). \f$\bar{\mathbf{a}}_{bc}\f$ (m/s²) is the
thickness-weighted depth mean of the baroclinic acceleration of (2-7), handed from the internal mode
at the start of each step and held fixed through the subcycle. \f$\mathcal{S}_{\mathrm{out}} \le 0\f$ is the
withdrawal part of \f$\mathcal{S}\f$: water that leaves carries its momentum with it, while an inflow carries
none and dilutes the local momentum.

Equation (2-9) differs in three ways from a full depth integration of (2-2) and (2-3), and the
differences are part of the formulation:

- **Horizontal viscosity.** The external mode has none; \f$\nu_h\f$ acts on the three-dimensional
  velocity only (Chapter 8).
- **Differential advection.** The depth integral of \f$\mathbf{u}\mathbf{u}\f$ differs from
  \f$H \bar{\mathbf{u}}\bar{\mathbf{u}}\f$ by the integral of the shear product
  \f$(\mathbf{u} - \bar{\mathbf{u}})(\mathbf{u} - \bar{\mathbf{u}})\f$. That difference is not passed
  to the external mode.
- **Friction depth.** With a storage curve (Chapter 9) the friction term uses a conveyance depth
  \f$h_c\f$ instead of \f$H\f$; the other terms keep \f$H\f$.

## 2.5 The sigma coordinate {#fvq_hydro_ch2_sigma}

FVQual's normalized vertical coordinate is

| | | | |
|---|---|---|---|
| \f[s = \frac{\eta - z}{H}, \qquad 0 \le s \le 1\f] | Normalized depth | (2-10) | |

with \f$s = 0\f$ at the free surface and \f$s = 1\f$ at the bed. A column is divided into \f$K\f$
layers by \f$K + 1\f$ normalized interfaces \f$0 = s_0 < s_1 < \cdots < s_K = 1\f$, the same in every
column. Without a minimum-thickness adjustment, interface \f$k\f$ of column \f$i\f$ is at

| | | | |
|---|---|---|---|
| \f[z_{i,k} = \eta_i - s_k H_i, \qquad \Delta z_{i,k} = z_{i,k} - z_{i,k+1} = (s_{k+1} - s_k) H_i\f] | Interface elevation and layer thickness | (2-11) | |

Because the \f$s_k\f$ are fixed, every interface moves with the surface in proportion to its height
above the bed: \f$\partial z_{i,k}/\partial t = (1 - s_k)\, \partial \eta_i / \partial t\f$. No layer
is ever added or removed. The output convention differs: the layered UGRID writer and the published
vertical coordinate use the CF ocean sigma \f$\sigma = -s\f$, from 0 at the surface to −1 at the bed.

**Layer continuity.** Integrating (2-1) over one cell of plan area \f$A_i\f$ between two moving
interfaces gives the finite-volume statement FVQual discretizes:

| | | | |
|---|---|---|---|
| \f[\frac{d V_{i,k}}{dt} + \sum_{e \in i} \chi_{i,e}\, q_{e,k} + A_i\left(\omega_{i,k} - \omega_{i,k+1}\right) = S_{i,k}\f] | Cell continuity | (2-12) | |

\f$V_{i,k}\f$ is the cell volume (m³), \f$q_{e,k}\f$ the volume flux (m³/s) through layer \f$k\f$ of
edge \f$e\f$ in the edge's normal direction, \f$\chi_{i,e} = \pm 1\f$ orients that flux outward
from column \f$i\f$, \f$S_{i,k}\f$ the placed source (m³/s), and \f$\omega_{i,k}\f$ the volume flux
through interface \f$k\f$ **relative to the moving interface**, per unit plan area (m/s, positive
upward). \f$\omega\f$ is zero at the bed and, for a consistent split, at the free surface, which
moves with the water. Chapter 5 shows how the code integrates (2-12) from the bed upward to obtain
\f$\omega\f$. Where the interface area differs from the plan area (a storage curve), the speed at
which water crosses the interface is \f$\omega A_i / A^{I}_{i,k}\f$, with \f$A^{I}_{i,k}\f$ the
interface area (Chapter 9).

## 2.6 Distributing the interfaces {#fvq_hydro_ch2_sigma_spec}

The normalized interfaces come from a `Mesh::SigmaSpec`, resolved by `SigmaSpec::resolve` with the
HydroCoupleSDK `SigmaLayering` tools:

| Distribution | Interfaces | Parameters |
|---|---|---|
| Uniform | \f$s_k = k / K\f$ | \f$K\f$ (`layerCount`, ≥ 1) |
| Stretched | \f$s_k = C(k/K)\f$ by (2-13) | \f$K\f$, \f$\theta > 0\f$, \f$0 \le b_\sigma \le 1\f$ |
| Explicit | supplied values | at least two values, first exactly 0, last exactly 1, strictly increasing |

| | | | |
|---|---|---|---|
| \f[C(s) = (1 - b_\sigma)\frac{\sinh(\theta s)}{\sinh \theta} + b_\sigma\, \frac{\tanh\left(\theta (s - \frac{1}{2})\right) + \tanh(\theta/2)}{2 \tanh(\theta/2)}\f] | Song–Haidvogel-style stretching | (2-13) | |

\f$C(0) = 0\f$ and \f$C(1) = 1\f$, and \f$C\f$ increases strictly for \f$\theta > 0\f$. \f$\theta\f$ sets
the intensity and \f$b_\sigma\f$ the blend (`SigmaSpec::b`, C API `blend`). With \f$b_\sigma = 0\f$ the layers are thinnest at the surface, the usual
choice for a thermally stratified reservoir. With \f$b_\sigma = 1\f$ the tanh term makes the layers thinnest
at **both** the surface and the bed and thickest at mid-depth: for \f$\theta = 5\f$ and \f$K = 10\f$,
\f$b_\sigma = 0\f$ gives layers from 0.7% to 39.4% of the depth (surface to bed), and \f$b_\sigma = 1\f$ gives
1.1%, 3.0%, 7.3%, 15.2%, 23.4%, 23.4%, 15.2%, 7.3%, 3.0%, 1.1%. The family follows Song and
Haidvogel (1994).

**Minimum layer thickness.** `HydroCouple::SDK::Tools::SigmaGridGenerator::build` maps the
normalized interfaces onto each column. It first forms the nominal thicknesses
\f$\Delta z_k = (s_{k+1} - s_k) H\f$. When the minimum thickness \f$\Delta z_{\min}\f$
(`minLayerThickness`, default 0.05 m) is positive:

- if \f$H < K \Delta z_{\min}\f$, all layers are set to \f$H / K\f$;
- otherwise every layer thinner than \f$\Delta z_{\min}\f$ is lifted to it, and the deficit
  \f$D = \sum_{\Delta z_k < \Delta z_{\min}} (\Delta z_{\min} - \Delta z_k)\f$ is taken from the
  other layers in proportion to their surplus \f$P = \sum_{\Delta z_k \ge \Delta z_{\min}} (\Delta z_k - \Delta z_{\min})\f$:

| | | | |
|---|---|---|---|
| \f[\Delta z_k \leftarrow \Delta z_k - (\Delta z_k - \Delta z_{\min}) \frac{D}{P}\f] | Proportional shrink of the thicker layers | (2-14) | |

Because \f$H \ge K \Delta z_{\min}\f$ implies \f$P \ge D\f$, no shrunk layer falls below the minimum,
and the column depth is preserved exactly. The interfaces are then accumulated from the surface
downward and the last one is pinned to the bed to absorb round-off. In shallow columns the actual
interfaces therefore depart from (2-11); the mesh stores the actual elevations, and every operator
reads them, not the nominal \f$s_k\f$. `LayeredMesh.MinimumThicknessIsEnforcedInShallowColumns` tests
the adjustment.

**Inputs.** A composition sets \f$K\f$ with `layer_count` (default 10) and may set explicit
interfaces with `sigma_interfaces` (\f$K + 1\f$ values). When both are supplied they must agree
("layer_count disagrees with sigma_interfaces"). The composition path always uses the default
minimum thickness of 0.05 m and has no stretching key. The C API's `FVQ_SigmaSpec`
(`distribution`, `layerCount`, `theta`, `blend`, `minLayerThickness`, `interfaces`,
`interfaceCount`) reaches every field. The `fvqual mesh` command takes `--layers`, `--theta` (with
\f$b_\sigma = 0\f$) and `--min-thickness` to inspect a sigma grid. Input syntax:
@ref fvq_engine_ch2_arguments "Engine Manual §2.2" and @ref fvq_engine_ch2_meshes "§2.3".

**Messages.** "layerCount must be at least 1"; "stretched layering requires theta > 0"; "stretching
blend b must lie in [0, 1]"; "explicit layering needs at least 2 interfaces"; "sigma distribution
must span [0, 1] exactly"; "sigma distribution must be strictly increasing (violated at interface
k)"; "minLayerThickness must be non-negative"; "minimum layer thickness must be non-negative";
"column c has non-positive depth (surface …, bed …)".

## 2.7 Sloping layers and the Haney ratio {#fvq_hydro_ch2_haney}

Where the bed slopes, the same \f$s\f$ in adjacent columns lies at different elevations, and a
horizontal pressure gradient evaluated along a layer is the small difference of two large terms.
Truncation error then appears as currents in water that should be at rest (Haney, 1991). Chapter 5 describes how
the pressure closure evaluates neighboring columns at a shared physical elevation to remove the
coordinate part of that error. As a screening, `LayeredMesh::haneyReport(limit)` computes for every
interior edge

| | | | |
|---|---|---|---|
| \f[r_e = \frac{\left\vert H_L - H_R \right\vert}{H_L + H_R}\f] | Bathymetric steepness ratio | (2-15) | |

with \f$H_L, H_R\f$ the depths of the two columns, and reports the largest ratio, the edge where it
occurs and the number of edges above the limit (default 0.2, the conventional target for sigma
models). `fvqual mesh` prints the summary and exits with failure when any edge exceeds the limit
(`--haney-limit` sets it). The ratio is a screening diagnostic, not an accuracy bound: the model
runs on a mesh that fails it, and a mesh that passes it can still carry spurious flow
(`InternalMode.QuiescentStratifiedBasinOverSteepBathymetryStaysNearlyAtRest` passes the screening
and still measures about 0.011 m/s of spurious velocity).

## 2.8 Assumptions and limitations

- Hydrostatic and Boussinesq approximations throughout; no atmospheric pressure gradient.
- One sigma layering for the whole domain. There are no z-levels and no hybrid z-sigma coordinate.
- The number of layers is fixed; in very shallow columns the layers become very thin, or equal
  when \f$H < K \Delta z_{\min}\f$.
- The external equations (2-9) omit horizontal viscosity and differential advection.
- A composition can neither stretch the layers nor change the minimum thickness.

## 2.9 Verification

| Test | What it shows |
|---|---|
| `SigmaSpec.UniformProducesEvenlySpacedInterfaces` | Uniform interfaces are \f$k/K\f$ |
| `SigmaSpec.InterfacesAreStrictlyIncreasing` | Stretched interfaces increase strictly |
| `SigmaSpec.SurfaceClusteringPutsThinnerLayersOnTop` | \f$b_\sigma = 0\f$ puts the thinnest layers at the surface |
| `SigmaSpec.ExplicitInterfacesArePassedThrough`, `SigmaSpec.MalformedSpecsAreRejected` | Explicit interfaces are used as given; malformed specifications are refused |
| `LayeredMesh.InterfacesDescendFromSurfaceToBed`, `LayeredMesh.ThicknessesSumToColumnDepth` | Interfaces run from \f$\eta\f$ to \f$b\f$ and the thicknesses sum to \f$H\f$ |
| `LayeredMesh.RaisingTheSurfaceStretchesLayersNotCounts` | A moved surface changes thicknesses, never the layer count |
| `LayeredMesh.MinimumThicknessIsEnforcedInShallowColumns` | Equation (2-14) and the equal-layer fallback |
| `LayeredMesh.HaneyReportPassesOnFlatBathymetry`, `LayeredMesh.HaneyReportFlagsSteepBathymetry` | Equation (2-15) |
| `VerticalCoordinate.*` (9 tests) | The published coordinate reports the mesh's own moving elevations, ordered surface to bed |
| `PressureClosure.TiltedSurfaceOverHomogeneousWaterIsExactlyZero` | The anomaly form of (2-7) |

## 2.10 Source map

| Item | File | Function |
|---|---|---|
| Sigma specification | [sigmaspec.cpp](../../../../../src/mesh/sigmaspec.cpp) | `SigmaSpec::resolve`, `resolvedLayerCount` |
| Interface placement and minimum thickness | HydroCoupleSDK, `hydrocoupletools/sigmagrid.cpp` | `SigmaLayering::uniform`, `stretched`, `validate`; `SigmaGridGenerator::build` |
| Layer geometry | [layeredmesh.cpp](../../../../../src/mesh/layeredmesh.cpp) | `LayeredMesh::build`, `updateSurface`, `regenerate`, `haneyReport` |
| Composition keys | [fvqualcomponent.cpp](../../../../../src/component/fvqualcomponent.cpp) | `FVQualComponent::readReservoirArguments` |
| `fvqual mesh` | [main.cpp](../../../../../apps/fvqual/main.cpp) | `runMeshCommand` |
