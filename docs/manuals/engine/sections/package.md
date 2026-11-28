@page fvq_meshpackage Inside a mesh package — JSON, NetCDF and 3D indices

Import writes a pair. For `basin.mesh.json` the companion is `basin.mesh.nc` in the same directory. Give the composition the JSON URI to load geometry **and** attributes. A raw UGRID URI supplies the topology and node coordinates alone. The component accepts local file references. A raw list of coordinates inside the composition's `mesh` argument is not its JSON input format.

## Manifest dictionary

| Fields | Type, shape and interpretation |
|---|---|
| `schema`, `version` | Required strings `hydrocouple-mesh-package` and `1.0`. |
| `mesh`, `mesh_name` | Companion path resolved relative to the manifest, and the NetCDF mesh-topology variable. The importer writes `mesh2d`. |
| `horizontal_crs`, `vertical_datum`, `elevation_kind` | Projected coordinate reference or `LOCAL`, declared vertical datum, and `bed-elevation` or `terrain-elevation`. |
| `horizontal_units`, `vertical_units`, `positive` | Package values must be `m`, `m`, `up`. Source units remain in provenance. |
| `node_ids`, `face_ids`, `region_tags` | Arrays of strings. One unique nonempty source ID per node or face in package order. One tag per face, possibly empty. |
| `roughness`, `initial_depth_m` | Each is empty or has one finite, nonnegative value per face. The component applies package roughness. An explicit initial stage overrides depth-derived stage. |
| `boundaries` | Array of objects with `nodes` (two internal indices), `type`, `parameters` (strings) and `group`. Endpoints must identify one unique exterior edge. |
| `source_sections`, `provenance` | Objects retaining additional native section rows, original filename, input format, source units, headers, source fingerprint and quad conversion. These records document import history. |
| `geometry_fingerprint` | Content identifier checked against the geometry read back from the companion. Regenerate the pair after geometry edits. |

## Read the array layout

For the @ref fvq_meshtext case, run `ncdump -h basin.mesh.nc` to inspect the header and `ncdump -v mesh2d_face_nodes basin.mesh.nc` to see the connectivity. The latter uses an underscore for a fill value. Read the variable names from the topology attributes when inspecting other UGRID producers.

| NetCDF item | Shape in this case | Values or interpretation |
|---|---|---|
| `mesh2d` | Scalar topology variable | `cf_role="mesh_topology"`, `topology_dimension=2`. Its `node_coordinates` and `face_node_connectivity` attributes name the arrays below. |
| `mesh2d_node_x`, `mesh2d_node_y`, `mesh2d_node_z` | Six values per array | In package node order. Node 1 has (10, 0, −5) m. |
| `mesh2d_face_nodes` | Three rows × four slots | Rows are `[1,4,2,_]`, `[4,5,2,_]`, `[0,1,2,3]`. The writer declares `start_index=0` and `_FillValue=-1`. Ignore fill entries. For other producers consult their actual start index, which the SDK accepts as zero or one. |
| `time` | Zero records at import | The companion holds horizontal geometry. Simulation time, moving interfaces and model results are separate products. |

In the in-memory mesh, the same connectivity is stored without padding: `faceNodes=[1,4,2,4,5,2,0,1,2,3]`, `faceNodeOffsets=[0,3,6,10]`. Face f uses entries from offset f up to, but excluding, offset f+1. The horizontal mesh builds unique edges from consecutive pairs, including the closing edge. Nodes 1 and 2 form a shared edge between faces 0 and 2. Nodes 0 and 1 border only face 2. Prescribed lateral open boundaries can attach only to edges with one incident face.

## Follow a face down the column

FVQual averages the elevations of the vertices of a supplied face to obtain its bed. With no node Z on a raw mesh, the component uses the configured uniform negative depth. Without an explicit stage, the component starts at bed plus package initial depth when available, otherwise at stage 0 m. Every column must initially have water above its bed. The component first requires a package labelled `bed-elevation`. Even a geometrically valid bed mesh fails initialization when the assigned stage leaves a face dry.

In face 2 of this example the bed is −5 m, stage is 0 m and area is 100 m². The composition in @ref fvq_meshcase sets normalized interfaces `[0,0.2,0.6,1]`, measured from surface toward bed. For a straight-sided column the physical interface is stage minus that fraction of the water depth. There are four interfaces and three state values per face.

| Face 2 layer | Flattened cell index | Top to bottom (m) | Thickness (m) | Initial volume (m³) |
|---|---|---|---|---|
| 0 | 6 | 0 to −1 | 1 | 100 |
| 1 | 7 | −1 to −3 | 2 | 200 |
| 2 | 8 | −3 to −5 | 2 | 200 |

Use `cell = face * layer_count + layer`. The first six cells belong to the two triangles. Each triangle holds 250 m³ and the quad holds 500 m³. For measured profiles retain the time-dependent stage and physical layer elevations. For W2 width-derived storage see @ref fvq_storage.

## Interpreting inspection failures

| Result or diagnostic | What to examine in the input |
|---|---|
| Unknown node ID or repeated vertex | In SMS, check the explicit node IDs. In SWMM, count vertex rows from zero. Omit a repeated closing vertex. |
| T-junction, crossing edges, or nonconvex quad | Insert matching vertices on both sides of each shared edge. Reorder face vertices around the perimeter or remesh the affected patch. |
| Boundary pair rejected | Match source IDs through `node_ids`. Check that the nodes are consecutive in one exterior face and that another condition has not claimed that edge. |
| Fingerprint disagrees | Check whether the manifest and NetCDF came from the same import. A renamed or edited companion can carry different connectivity. |
| Valid geometry, unexpected volume | Compare the declared datum, z units, face bed, initial depths and any explicit stage override. Check the wet plan area and independent stage–storage observations. |

Compare `connected_domains` with the number of intended water bodies, and `boundary_loops` with the outer perimeter and island outlines. `minimum_normal_distance_m` and `maximum_nonorthogonality_degrees` help locate a need for grid-quality review. `geometry_valid` records a successful topological inspection. The report deliberately leaves `reservoir_ready` false. [Inspection code](../../../../apps/fvqual/meshimport.cpp) · [Component initialization](../../../../src/component/fvqualcomponent.cpp) · [UGRID reader](https://github.com/HydroCouple/HydroCoupleSDK/blob/fd1ad071cb9c5b08e81b25291417c947204697ec/src/hydrocouplesdk/io/ugridreader.cpp)
