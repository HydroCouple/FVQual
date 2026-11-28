@page fvq_hydro_ref_ch3_mesh Chapter 3: Horizontal Mesh and Finite-Volume Discretization

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

FVQual's three-dimensional mesh is never stored as polyhedra. It is the product of a
two-dimensional horizontal mesh, which never changes during a run, and a layer count. This chapter
describes the horizontal mesh — which polygons it accepts, how it is validated, and the geometry it
precomputes — the indexing of cells, interfaces and edge layers, and the three discrete operators
that every hydrodynamic term is built from: the edge-flux divergence, the Green–Gauss gradient and
the two-point flux with its non-orthogonal correction. The mesh file formats and the import commands
are in @ref fvq_engine_ch2_meshes "Engine Manual §2.3".

## 3.1 Faces, columns and edges

A mesh face is a polygon in plan; it is the footprint of one water column. A face's control volume
in the external mode is the whole column; in the internal mode it is divided into \f$K\f$ cells.
`Mesh::HorizontalMesh::build` accepts a UGRID-congruent `MeshDefinition` (node coordinates, optional
node elevations, and face–node connectivity in compressed-row form) and accepts:

- **Triangles** and any **simple polygon** of three or more nodes. Polygons with more than four nodes
  are accepted and counted separately by the geometry report.
- **Quadrilaterals only if strictly convex**: every turn at the four corners must have the same
  nonzero orientation ("face f is not a strictly convex quadrilateral"). A quad remains one face;
  it is not split into triangles.

**Validation.** The build refuses a mesh, with the message in quotes, when:

| Condition | Message |
|---|---|
| The definition is invalid or has no faces | the definition's own message; "horizontal mesh has no faces" |
| A coordinate or elevation is not finite | "horizontal mesh has non-finite coordinates or elevations" |
| A face has fewer than three nodes, repeats a node, or has a zero-length edge | "face f has fewer than 3 nodes", "face f repeats a node", "face f has a zero-length edge" |
| A face's edges cross each other | "face f is not a simple polygon" |
| A face has zero area | "face f is degenerate (zero or ill-defined area)" |
| An edge is shared by three faces | "edge (a, b) is shared by more than two faces (non-manifold mesh)" |
| Two faces traverse a shared edge in the same direction | "adjacent faces overlap or traverse a shared edge in the same direction" |
| A centroid lies on the wrong side of an edge | "edge e has a nonpositive centroid-to-face normal distance" |
| Two distinct used nodes have identical coordinates | "distinct used nodes a and b have duplicate coordinates; merge and remap explicitly" |
| Faces overlap, cross, contain each other's vertices, or meet in a T-junction | "faces f and g overlap (crossing edges)", "… overlap (contained vertex)", "… have a T-junction or partially overlapping edges" |
| A boundary node joins other than two boundary edges | "boundary branches at node n (non-manifold vertex)" |

The overlap search uses a median-split bounding-box tree over the faces, so its cost grows with
local candidates rather than with every pair of faces. Holes (islands) and separate domains are
valid; the geometry report counts them (§3.6).

## 3.2 Precomputed geometry {#fvq_hydro_ch3_geometry}

All arrays are structure-of-arrays and stable after the build.

**Faces.** The signed area of face \f$i\f$ with nodes \f$(x_j, y_j)\f$, \f$j = 0, \dots, m-1\f$,
taken relative to its first node for round-off control, is

| | | | |
|---|---|---|---|
| \f[A_i = \frac{1}{2}\sum_{j=0}^{m-1}\left[(x_j - x_0)(y_{j+1} - y_0) - (x_{j+1} - x_0)(y_j - y_0)\right]\f] | Shoelace area (indices modulo \f$m\f$) | (3-1) | |
| \f[x_{c,i} = x_0 + \frac{1}{6A_i}\sum_{j}(x_j + x_{j+1} - 2x_0)\, c_j, \qquad y_{c,i} = y_0 + \frac{1}{6A_i}\sum_{j}(y_j + y_{j+1} - 2y_0)\, c_j\f] | Area centroid; \f$c_j\f$ is the bracket in (3-1) | (3-2) | |

A face wound clockwise (negative area) is reversed, so every face is counter-clockwise. The face's
bed elevation \f$b_i\f$ is the mean of its node elevations (zero when the definition has none). The
component overwrites it with the same per-face node mean for a supplied mesh that carries node
elevations, and otherwise (including the generated rectangular basin of `geometry_counts` and
`geometry_values`) with minus the basin depth of `geometry_values`.

**Edges.** Edges are unique: the first face that names an edge becomes its *left* face and fixes its
direction; a second face becomes its *right* face; a boundary edge has no right face (`kNoFace`).
For an edge from node \f$a\f$ to node \f$b\f$ with length
\f$L_e = \sqrt{(x_b - x_a)^2 + (y_b - y_a)^2}\f$, the unit normal is the tangent rotated by
\f$-90^\circ\f$,

| | | | |
|---|---|---|---|
| \f[\mathbf{n}_e = \frac{1}{L_e}\left( y_b - y_a,\; -(x_b - x_a) \right)\f] | Edge normal, out of the left face | (3-3) | |

which points out of the left face and into the right face. Each edge also stores its midpoint, the
**centroid distance** \f$d_e\f$ (between the two centroids, or from the left centroid to the
midpoint on the boundary) and the **normal distance**

| | | | |
|---|---|---|---|
| \f[\delta_e = \mathbf{n}_e \cdot (\mathbf{x}_{m,e} - \mathbf{x}_{c,L}) + \mathbf{n}_e \cdot (\mathbf{x}_{c,R} - \mathbf{x}_{m,e})\f] | Normal distance between centroids | (3-4) | |

with \f$\mathbf{x}_{m,e}\f$ the midpoint; on the boundary only the first term is kept. Both terms
must be positive, which is the "centroid on the wrong side" check of §3.1. \f$\delta_e\f$ is the
gradient denominator of the scalar two-point flux (Chapter 8); \f$d_e\f$ is used by the horizontal
momentum viscosity (Chapter 8) and, through its smallest interior value \f$d_{\min}\f$
(`minimumCentroidDistance()`), by the internal time step (Chapter 5).

**Face–edge lists.** For every face the edges are stored in compressed-row form
(`faceEdgeOffsets`, `faceEdges`) in node order.

## 3.3 Cells, interfaces and edge layers

The layered mesh indexes everything arithmetically:

| Entity | Index | Count |
|---|---|---|
| Cell \f$(i, k)\f$, \f$k = 0\f$ at the surface | `cell(i, k) = i * K + k` | \f$N_c K\f$ |
| Interface \f$(i, k)\f$, \f$k = 0\f$ at the surface, \f$K\f$ at the bed | `interfaceSlot(i, k) = i * (K + 1) + k` | \f$N_c (K + 1)\f$ |
| Edge layer \f$(e, k)\f$ | `e * K + k` | \f$N_e K\f$ |

\f$N_c\f$ is the number of columns and \f$N_e\f$ the number of edges. A column's cells are
contiguous, so every vertical operator is a tridiagonal sweep over one contiguous slice, and every
horizontal operator is the fixed edge list repeated per layer. This is also the layered-2D UGRID
layout of the output files (@ref fvq_engine_ch3_files "Engine Manual Chapter 3").

## 3.4 The finite-volume update {#fvq_hydro_ch3_divergence}

Every conservative operator in FVQual has the same shape. For a cell (or column) quantity \f$U_i\f$
with an edge flux \f$F_e\f$ defined in the direction of \f$\mathbf{n}_e\f$,

| | | | |
|---|---|---|---|
| \f[\frac{d}{dt}\left(A_i U_i\right) = -\sum_{e \in i} \chi_{i,e}\, L_e F_e + \ldots, \qquad \chi_{i,e} = \left\{ \begin{array}{rl} +1 & i \mathrm{\ is\ the\ left\ face\ of\ } e \\ -1 & i \mathrm{\ is\ the\ right\ face\ of\ } e \end{array} \right.\f] | Edge-flux divergence | (3-5) | |

The code evaluates it in two passes. The **edge pass** computes \f$F_e\f$ once per edge and stores
it per edge. The **gather pass** loops over cells and sums the edges each cell owns, with the sign
\f$\chi_{i,e}\f$. Because each edge's flux is computed once and enters the two adjacent cells with
opposite signs, the sum of \f$A_i U_i\f$ over the domain changes only through boundary edges and
sources; interior exchange conserves it to round-off. Storing per edge instead of scattering into
cells makes both passes free of write conflicts, so they run in parallel without atomics or
coloring; the one remaining shared accumulator, the per-boundary flux tally of the external mode,
uses an atomic update over boundary edges only.

**Boundary edges** carry a ghost state in the external mode (a wall or an open boundary, Chapter 4
and Chapter 11). In the internal mode the layer fluxes of boundary edges are set to zero, and water
crossing an open boundary enters the three-dimensional cells as a placed source instead
(Chapter 11).

**Vertical faces.** The horizontal face between columns \f$L\f$ and \f$R\f$ in layer \f$k\f$ has
area \f$L_e \bar h_{e,k}\f$ with \f$\bar h_{e,k} = (\Delta z_{L,k} + \Delta z_{R,k})/2\f$. The layer
flux, the momentum viscosity and the scalar diffusion all use this prismatic face area, also in a
column that carries a storage curve (Chapter 9).

## 3.5 Gradients and two-point fluxes {#fvq_hydro_ch3_gradients}

Three discrete gradient constructions appear in the hydrodynamics:

**Green–Gauss.** The cell-average gradient of a face quantity \f$\phi_e\f$ is

| | | | |
|---|---|---|---|
| \f[\nabla \phi \big\vert_i \approx \frac{1}{A_i}\sum_{e \in i} \chi_{i,e}\, L_e\, \phi_e\, \mathbf{n}_e\f] | Green–Gauss gradient | (3-6) | |

Because \f$\sum_{e \in i} \chi_{i,e} L_e \mathbf{n}_e = 0\f$ for every closed polygon, a uniform
\f$\phi_e\f$ gives exactly zero. The pressure closure (Chapter 5) uses this form with
\f$\phi_e\f$ the density-anomaly integral at a shared elevation; the bed-pressure correction of the
external mode (Chapter 4) relies on the same identity.

**Two-point flux.** The diffusive flux of a scalar \f$c\f$ from cell \f$L\f$ to cell \f$R\f$ through
an edge is approximated by

| | | | |
|---|---|---|---|
| \f[F_e \approx -K\, L_e \bar h_{e,k}\, \frac{c_R - c_L}{\delta_e}\f] | Two-point flux | (3-7) | |

which is exact only when the line between the centroids is normal to the edge. On a skewed mesh the
scalar diffusion adds a correction from least-squares cell gradients (Chapter 8).

**Least squares.** The cell gradient \f$\mathbf{g}_i\f$ minimizes
\f$\sum_e w_e (\mathbf{g}_i \cdot \Delta\mathbf{x}_e - \Delta c_e)^2\f$ with
\f$w_e = 1/\Vert \Delta\mathbf{x}_e \Vert^2\f$ over the face's neighbors; a boundary edge contributes
the direction \f$\mathbf{n}_e\f$ with \f$\Delta c = 0\f$ and weight 1 (a homogeneous Neumann
condition). The resulting 2×2 system is solved directly; when its determinant is below
\f$10^{-12}(\mathrm{tr})^2\f$ the gradient falls back to a diagonal scaling. The weighted form is exact
for a linear field on a conforming stencil.

## 3.6 Geometry report {#fvq_hydro_ch3_report}

`HorizontalMesh::geometryReport` describes a built mesh; `fvqual inspect-mesh` writes it as
`fvqual-mesh-qualification` JSON. It reports the number of triangles, quads and larger polygons; the
number of boundary edges, **boundary loops** (connected rings of boundary edges: one outer outline
plus one per island) and **connected domains** (face-adjacency components); the smallest and largest
face areas; the smallest normal distance \f$\min_e \delta_e\f$; the largest **non-orthogonality**
angle

| | | | |
|---|---|---|---|
| \f[\alpha_e = \arccos\left( \frac{\mathbf{n}_e \cdot \Delta\mathbf{x}_e}{\Vert \Delta\mathbf{x}_e \Vert} \right)\f] | Angle between the centroid line and the edge normal | (3-8) | |

and the largest **relative closure error** \f$\Vert \sum_e \chi_{i,e} L_e \mathbf{n}_e \Vert / \sum_e L_e\f$
over faces, which is round-off for a valid mesh. These are descriptions of the geometry, not
statements of accuracy: a valid mesh can have large non-orthogonality, and the report does not
check bathymetry, wet columns or solver convergence. `fvqual mesh` adds the layered totals and the
Haney screening of Chapter 2.

## 3.7 Assumptions and limitations

- A horizontal face is one column for the whole run; there is no adaptive refinement.
- The external-mode reconstruction is first order (Chapter 4); the scalar transport is second order
  where it uses MUSCL (Water Quality Reference Manual). Non-orthogonal meshes add error to the
  two-point fluxes that only the scalar diffusion corrects (Chapter 8); the momentum viscosity and
  the layer flux do not.
- Vertical faces between columns use the prismatic area \f$L_e \bar h_{e,k}\f$ even where a column has
  a storage curve.
- The face bed is the mean of its node elevations; the bathymetry inside a face is not resolved
  except through a storage curve.

## 3.8 Verification

| Test | What it shows |
|---|---|
| `HorizontalMesh.SingleTriangleGeometry`, `HorizontalMesh.ClockwiseWindingIsNormalized` | (3-1) to (3-3); winding normalization |
| `HorizontalMesh.SharedEdgeIsCountedOnce`, `HorizontalMesh.EdgeNormalsAreUnitAndPointLeftToRight` | Unique edges, left and right faces, normal orientation |
| `HorizontalMesh.MixedTriQuadMesh`, `HorizontalMesh.QuadStripHasExpectedTopology`, `HorizontalMesh.EdgeSumPerFaceMatchesNodeCount` | Mixed meshes and the face–edge lists |
| `HorizontalMesh.NonManifoldMeshIsRejected`, `HorizontalMesh.DegenerateFaceIsRejected`, `HorizontalMesh.NodeElevationsAverageOntoFaces` | Refusals; the face bed |
| `MeshQualification.GlobalDefectsCannotBecomeDisconnectedFluxDomains` | Overlaps, T-junctions and branching boundaries are refused |
| `MeshQualification.ConvexPolygonsAndIrregularBedRemainValidControlVolumes` | Polygons beyond quads and irregular beds build valid control volumes |
| `MeshQualification.SurfaceSeicheMatchesTheoryOnNativeTriQuadChannels`, `MeshQualification.InternalSeicheRemainsPhysicalAcrossCellTypes` | Wave speeds on triangle, quad and mixed channels |
| `MeshQualification.CorpusClosesGeometryAndConservesStillWaterAndUniformTracer` | Closure error, still water and a uniform tracer across a corpus of meshes |
| `MeshQualification.MixedSkewedAndGradedCirculationIsBoundedAndConservative` | Conservation and bounds on skewed, graded meshes |
| `CompletionMesh.ImportedRegionalMeshRetainsCellsAndConservesAClosedReservoir`, `CompletionMesh.RejectsNonfiniteAndConcaveQuadsAndPreservesProjectedGeometry` | An imported regional mesh keeps its cells and conserves; concave quads are refused |
| `LayeredMesh.DimensionsAndIndexing` | The indexing of §3.3 |

## 3.9 Source map

| Item | File | Function |
|---|---|---|
| Build and validation | [horizontalmesh.cpp](../../../../../src/mesh/horizontalmesh.cpp) | `HorizontalMesh::build`, `validateGlobalGeometry`, `signedArea`, `polygonCentroid` |
| Geometry report | [horizontalmesh.cpp](../../../../../src/mesh/horizontalmesh.cpp) | `HorizontalMesh::geometryReport`, `minimumCentroidDistance` |
| Indexing | [layeredmesh.h](../../../../../include/fvqual/mesh/layeredmesh.h) | `LayeredMesh::cell`, `interfaceSlot` |
| Edge pass and gather (external) | [barotropicsolver.cpp](../../../../../src/hydro/barotropicsolver.cpp) | `BarotropicSolver::accumulateFluxes` |
| Green–Gauss pressure gradient | [pressureclosure.cpp](../../../../../src/hydro/pressureclosure.cpp) | `HydrostaticPressureClosure::baroclinicAcceleration` |
| Two-point flux and least squares | [horizontaldiffusion.cpp](../../../../../src/hydro/horizontaldiffusion.cpp) | `InternalModeSolver::applyHorizontalDiffusion` |
| `inspect-mesh` report | [meshimport.cpp](../../../../../apps/fvqual/meshimport.cpp) | mesh inspection command |
