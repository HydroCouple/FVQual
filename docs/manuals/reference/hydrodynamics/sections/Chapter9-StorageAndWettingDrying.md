@page fvq_hydro_ref_ch9_storage Chapter 9: Storage, Moving Sigma Layers, Wetting and Drying

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

A column can hold the right volume and still exchange water wrongly across its faces, and the
reverse. This chapter defines how FVQual computes the water a cell holds — for a prismatic column and
for a column with a storage (hypsographic) curve — how the stage follows from a volume, how the
friction depth of a narrowing section is computed, how the sigma layers are regenerated as the
surface moves, and what happens when a column becomes shallow or dry.

## 9.1 Scope

Every column is a prism on its plan area unless it carries a **storage curve**, a table of plan area
against elevation. A curve changes the cell volumes, the interface areas, the external mode's
continuity, its friction depth and its Courant limit. It does not change the horizontal faces between
columns, the momentum flux or the gravity-wave speed (Chapter 4). In a composition, storage curves
come only from a CE-QUAL-W2 bathymetry import (@ref fvq_engine_ch2_w2 "Engine Manual §2.8"); native
and C++ callers set them with `LayeredMesh::setHypsography`.

## 9.2 Cell volumes and storage curves {#fvq_storage}

**Prismatic column.** With plan area \f$A_i\f$ (m²), a cell between interfaces \f$z_{k+1}\f$ and
\f$z_k\f$ holds \f$V_{i,k} = A_i\, \Delta z_{i,k}\f$, and every interface has area \f$A_i\f$. A 50 m²
face at 5 m depth with three uniform layers holds 83.333 m³ per layer. A rise of 0.06 m adds 3 m³ to
the face: every layer thickens by 0.02 m and gains 1 m³, so a uniform tracer must take up exactly that
water to stay uniform.

**Storage curve.** A curve is a set of samples \f$(z_j, A_j)\f$ with strictly increasing elevations
and non-decreasing areas. Between samples the area is linear in elevation; below the lowest and
above the highest sample it is held constant (clamped, not extrapolated):

| | | | |
|---|---|---|---|
| \f[A_i(z) = \left\{ \begin{array}{ll} A_0 & z \le z_0 \\ A_j + \frac{z - z_j}{z_{j+1} - z_j}\left( A_{j+1} - A_j \right) & z_j < z < z_{j+1} \\ A_{J} & z \ge z_J \end{array} \right.\f] | Plan area at elevation \f$z\f$ | (9-1) | |
| \f[V_{i,k} = \int_{z_{k+1}}^{z_k} A_i(z)\, dz\f] | Cell volume, integrated exactly | (9-2) | |
| \f[A^{I}_{i,k} = A_i(z_{i,k})\f] | Interface area | (9-3) | |

`LayeredMesh::storageBetween` evaluates (9-2) exactly by splitting the interval at every sample
inside it and applying the trapezoid rule to each linear piece, so a cell that straddles a kink in the
curve carries no quadrature error. Without a curve it returns \f$A_i \Delta z\f$ bit for bit. A 2 m
layer whose area tapers from 40 m² at the top to 10 m² at the bottom holds
\f$2 \times (40 + 10)/2 = 50\f$ m³, not the 80 m³ its top area implies, and exchanges vertically with
the layer below through the shared 10 m² interface.

**Which area is used where.** The interface area \f$A^I\f$ carries every vertical exchange: the
vertical viscosity and diffusion conductances (7-12), the wind stress row (surface interface) and
the bed drag row (bed interface) of (5-10), the conversion of \f$\omega\f$ to a crossing speed
(5-18), and the surface heat and penetrating radiation (Water Quality Reference Manual). The cell
volume \f$V\f$ carries every inventory. The plan area \f$A_i\f$ of the horizontal mesh still carries
the horizontal flux divergence, the vertical flux per plan area \f$\omega\f$ and the external
momentum. The vertical faces between columns keep their prismatic area \f$L_e \bar h_{e,k}\f$.

**Validation.** `LayeredMesh::setHypsography` needs at least two samples, one area per elevation,
non-negative areas, strictly increasing elevations and areas that do not decrease upward (a
non-monotone curve would make the stage a non-unique function of volume): "hypsography needs at least
two samples to interpolate between", "hypsography needs one area per elevation; got m and n",
"hypsographic area must be non-negative", "hypsographic elevations must increase strictly",
"hypsographic area must not decrease with elevation", "storage area must be positive at every
sampled elevation", "column c is out of range", "attach the horizontal mesh with build() before
setting hypsography". The lowest area must be positive because the external mode divides by the area
at the surface, and a zero area divides by zero when the pool reaches it; the mesh refuses it when
the curve is set, as the external solver does. After setting curves, call `updateSurface` once to
recompute the volumes. The internal mode copies every curve to the external solver at
initialization.

## 9.3 Stage from volume {#fvq_hydro_ch9_stage}

The external mode with a curve advances volume (Chapter 4), so it needs the inverse of
\f$\mathcal{V}_i(\eta) = \int_{b_i}^{\eta} A_i(z)\, dz\f$. `stageFromStorage` walks the segments up
from the bed, accumulating their trapezoid volumes, until the segment that contains the target
volume \f$V\f$. Inside it the area is linear, \f$A = a_0 + \gamma_A d\f$ with \f$d\f$ the height above the
segment base, so the remaining volume \f$V_r\f$ satisfies a quadratic with the closed-form root

| | | | |
|---|---|---|---|
| \f[\frac{\gamma_A}{2} d^2 + a_0 d - V_r = 0 \quad\Rightarrow\quad d = \frac{-a_0 + \sqrt{a_0^2 + 2 \gamma_A V_r}}{\gamma_A}\f] | Height within the segment | (9-4) | |

with \f$d = V_r / a_0\f$ when \f$\vert\gamma_A\vert < 10^{-12}\f$ m (\f$\gamma_A\f$ is the area gradient of the segment, m²/m). Above the highest sample the area is
constant. Because the forward integral and the inverse use the same piecewise construction as the
mesh's cell volumes, the external stage and the internal volumes agree to the bit, and the
mode-consistency residual stays at round-off (`Hypsography.ModeConsistencyHoldsOnAHypsographicMesh`,
below \f$10^{-10}\f$ m/s while water is pushed in at one end).

## 9.4 Conveyance depth {#fvq_hydro_ch9_conveyance}

Manning drag goes as \f$H^{-4/3}\f$, and the external mode's depth \f$H = \eta - b\f$ is the depth at
the column's deepest point. Almost none of a natural section is that deep, so using \f$H\f$
underestimates friction, most where the curve is steepest. For a column with a curve, the friction
term (4-15) uses the **conveyance depth**: the single depth that gives the section's total Manning
conveyance, for a wide section with width \f$dA/dz\f$ at elevation \f$z\f$ and depth \f$\eta - z\f$
over it:

| | | | |
|---|---|---|---|
| \f[h_c = \min\left( H,\ \left[ \frac{1}{A(\eta)} \left( A(b)\, H^{5/3} + \int_{\max(b, z_0)}^{\eta} (\eta - z)^{5/3}\, \frac{dA}{dz}\, dz \right) \right]^{3/5} \right)\f] | Conveyance depth (m) | (9-5) | |

The first term is the area at or below the bed, which conveys at the full depth. The integral is
evaluated segment by segment over the curve's own breakpoints, each segment contributing
\f$\left( \eta - z_{\mathrm{mid}} \right)^{5/3} \Delta A\f$ at its midpoint, which is exact for the
linear factor and accurate for the 5/3 power over one segment. There is no free parameter. The limits
show what it means:

- A **prismatic** column (all its area at the bed) gives \f$h_c = H\f$, so columns without a curve and
  columns with a constant curve are unchanged.
- A **triangular** column (area linear from zero at the bed) gives
  \f$h_c = (3/8)^{3/5} H = 0.555 H\f$, between its storage depth \f$H/2\f$ and \f$H\f$.
- A column whose area grows as the square of the height above the bed (the DeGray shape) gives
  \f$h_c = (9/44)^{3/5} H = 0.386 H\f$ against a storage depth of about \f$H/3\f$; the drag coefficient
  rises by about \f$(1/0.386)^{4/3} \approx 3.6\f$.

\f$h_c\f$ is used only when it exceeds the dry depth. Continuity, the pressure flux and the wave
speeds still use \f$H\f$. The internal mode's bed drag (5-12) uses the same friction depth, at the
start-of-step surface.

## 9.5 The external Courant limit with storage

With a curve, the area in (4-16) is the mean plan area of the water held,
\f$\min\left( A(\eta), \mathcal{V}(\eta)/H \right)\f$, instead of the surface area. A column 20 m deep
can hold a small fraction of 20 m times its surface area; the source records that a step sized on the surface area drained
narrow columns within one step under strong wind
(`Barotropic.AnImpulsiveGustOverATaperingBasinDoesNotEmptyIt`).

## 9.6 Moving sigma layers {#fvq_hydro_ch9_moving_layers}

The layer count never changes; the layers stretch and compress with the surface. At stage 16 of every
internal step (§1.4), `LayeredMesh::updateSurface(η)` takes the new external surface and regenerates,
for every column:

1. the interface elevations by the sigma rules and the minimum thickness of Chapter 2 (2-11, 2-14);
2. the column depth \f$H = \eta - b\f$ and the layer thicknesses;
3. the interface areas (9-3) and the cell volumes (9-2).

It then advances the mesh's **geometry epoch**, which output views and the C API use to detect that
the geometry arrays changed. The cell volumes of the start of the step were saved at stage 10, so the
transport and the vertical-flux diagnosis (5-16) see both. Because \f$\omega\f$ closes each cell's
continuity with exactly that volume change, a transported scalar divided by the new volume reproduces a
uniform field (`InternalMode.UniformTracerStaysUniformUnderForcing`). The surface elevation that
regenerates the mesh is the external mode's, so the layered mesh, the external solver and the state
store's \f$\eta\f$ agree after every step.

**Initial surface.** The component builds the layered mesh from `initial_surface_elevation_m` (one
value or one per face), or else from the mesh package's `initial_depth_m` added to the bed, or else
zero, and refuses a surface at or below the bed in any face ("initial water surface must lie above bed
in every face"). Input syntax: @ref fvq_engine_ch2_arguments "Engine Manual §2.2".

## 9.7 Storage curves from CE-QUAL-W2 segments

`IO::W2Bathymetry::applyHypsography` turns each active W2 segment into one column's curve. It samples
the plan area \f$B_k \Delta x\f$ (layer width times segment length) at each wetted W2 layer's
**midpoint**, deepest first. Where W2 narrows upward, which a storage curve cannot represent, the wider
value below is held. A segment with fewer than two wetted layers has no curve ("segment s has fewer
than two wetted layers, so it has no storage curve"). The lateral variants spread a segment over
several columns (`applyLateralHypsography`, `applyPlannedHypsography`). The import commands and file
grammar are in @ref fvq_engine_ch2_w2 "Engine Manual §2.8".

Sampling at midpoints with linear interpolation preserves the total volume of the W2 column (with the
surface at the top of its highest wetted layer), but it does not reproduce each W2 layer's own volume
where adjacent widths differ: for two layers of thickness \f$h\f$ and widths
\f$B_1\f$ (lower) and \f$B_2\f$, the lower layer receives \f$h(7B_1 + B_2)/8\f$ and the upper
\f$h(B_1 + 7B_2)/8\f$, which sum to \f$h(B_1 + B_2)\f$. Since FVQual's sigma layers do not coincide
with W2 layers, the column storage–stage curve is the quantity to check; the DeGray application
compares it with the W2 widths (@ref fvq_application_ch4_degray).

## 9.8 Wetting and drying {#fvq_hydro_ch9_wetting_drying}

**External mode.** The external solver handles wet and dry columns: the reconstruction (4-4) lets a
higher bed block flow at rest, the signal speeds switch to the dry-front estimates, a column at or
below the dry depth \f$h_{\mathrm{dry}} = 10^{-3}\f$ m carries no momentum and no wave speed, and
negative depths are clamped (Chapter 4). A standalone external run wets and dries
(`Barotropic.LakeAtRestWithEmergentBedIsExact`, `Barotropic.RitterDamBreakConvergesToTheAnalyticSolution`).

**Internal mode.** Three-dimensional wetting and drying is not implemented. `initialize` refuses any
column of zero depth ("column c is dry; the internal mode requires every column to be wet
(three-dimensional wetting and drying is deferred to F3.4)"). During a run, `updateSurface` refuses a
surface at or below the bed ("column c has a free surface at or below its bed (… <= …); every column
must be wet (three-dimensional wetting and drying is not implemented)"), the step fails, and a composition run stops with "advancing the
solver: …". Between those limits a column keeps all its layers however shallow it becomes: when
\f$H < K \Delta z_{\min}\f$ the layers are equal, \f$H/K\f$ thick, and the vertical Courant limit
(5-18) on those thin layers can collapse the internal step. A column the external mode treats as dry
(\f$0 < H \le h_{\mathrm{dry}}\f$) is still a wet column to the internal mode.

**Keeping columns wet.** The documented reservoir workflows assume every column stays wet. A column
drains when withdrawals or wind setdown exceed what the column holds: check the gross withdrawal limit
(Chapter 10), the storage-limited Courant step of §9.5, and whether a pump without level control can
empty its column (Chapter 10).

## 9.9 Assumptions and limitations

- Storage curves correct continuity, friction depth, vertical exchange areas and the external Courant
  area; they do not provide a sub-grid momentum formulation or a bank-pressure term.
- Curves are clamped outside their samples: a column deeper than its table keeps its deepest area.
- The internal mode cannot dry or rewet a column.
- The vertical faces between columns are prismatic, so a narrowing section exchanges horizontally
  through the full layer thickness times the edge length.

## 9.10 Verification

| Test | What it shows |
|---|---|
| `Hypsography.WithoutACurveTheMeshIsExactlyAPrism`, `Hypsography.AConstantCurveReproducesThePrismBitForBit` | No curve and a constant curve give the prism bit for bit |
| `Hypsography.ALinearTaperMatchesItsAnalyticVolume`, `Hypsography.ACellStraddlingAKinkIsStillExact` | (9-2) against the analytical integral, including across a kink |
| `Hypsography.InterfaceAreasAreTheCurveAtThatElevation`, `Hypsography.TheCurveIsClampedOutsideItsSamples` | (9-3) and the clamping of (9-1) |
| `Hypsography.TheVolumeElevationCurveFollowsTheHypsography`, `Hypsography.ASteepTaperConcentratesVolumeNearTheSurface` | Volume–elevation behavior of the curve |
| `Hypsography.MalformedCurvesAreRefused` | The validation rules of §9.2 |
| `Hypsography.TheStageFollowsTheStorageCurveWhenWaterIsAdded` | A known inflow gives the stage of (9-4) to \f$10^{-8}\f$ m, more than 0.05 m from the constant-area answer |
| `Hypsography.ModeConsistencyHoldsOnAHypsographicMesh`, `Hypsography.StillWaterStaysStillOnAHypsographicMesh` | Mode consistency below \f$10^{-10}\f$ m/s; still water stays still |
| `Hypsography.VerticalDiffusionUsesInterfaceAreaAndUnequalCellVolumes` | Vertical exchange through \f$A^I\f$ between unequal volumes |
| `Conveyance.APrismaticColumnConveysAtItsFullDepth`, `Conveyance.AColumnWhoseAreaIsConstantWithDepthAlsoConveysAtFullDepth` | The prismatic limit of (9-5) |
| `Conveyance.ATriangularColumnMatchesItsClosedForm`, `Conveyance.ANarrowingColumnConveysDeeperThanItsStorageAverage` | The closed forms of §9.4, within 2% of the depth for the DeGray shape |
| `Conveyance.ConveyanceDepthRisesWithStage`, `Conveyance.ADryOrInvertedColumnConveysNothing` | Monotone in stage; zero when dry |
| `Conveyance.AShelvedColumnFeelsMoreFrictionThanAPrismaticOne` | Under the same wind a shelved column ends slower than a prismatic one |
| `Conveyance.LakeAtRestStaysExactWithColumnVaryingStorageCurves` | Well-balancing with curves that differ from column to column |
| `LayeredMesh.TotalVolumeMatchesAreaTimesDepth`, `LayeredMesh.RaisingTheSurfaceStretchesLayersNotCounts`, `LayeredMesh.SurfaceBelowBedIsRejected` | Prismatic volumes, moving layers, the dry refusal |
| `W2Bathymetry.*` | The W2 conversion (`tests/test_w2bathymetry.cpp`) |

## 9.11 Source map

| Step | File | Function |
|---|---|---|
| Curves, cell volumes, interface areas | [layeredmesh.cpp](../../../../../src/mesh/layeredmesh.cpp) | `LayeredMesh::setHypsography`, `planArea`, `storageBetween`, `regenerate` |
| Moving layers | [layeredmesh.cpp](../../../../../src/mesh/layeredmesh.cpp) | `LayeredMesh::updateSurface` |
| External storage, inverse, conveyance | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::setHypsography`, `storageArea`, `storageVolume`, `stageFromStorage`, `conveyanceDepth` |
| Curves handed to the external mode | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::initialize` |
| W2 conversion | [w2bathymetry.cpp](../../../../../src/io/w2bathymetry.cpp) | `W2Bathymetry::applyHypsography`, `applyLateralHypsography`, `applyPlannedHypsography` |
| Initial surface | [fvqualcomponent.cpp](../../../../../src/component/fvqualcomponent.cpp) | `FVQualComponent::prepare` |
