@page fvq_meshtext Mesh source files — SWMM-2D and SMS 2DM

A horizontal mesh has one coordinate triple per vertex and one ordered list of vertices per face. List the vertices around each face perimeter. The last vertex connects back to the first, so write each vertex only once. Two neighboring faces share both endpoint *indices* of the common edge. Two vertices at the same coordinates with different indices create a broken seam. Write strictly convex quads and simple triangles. FVQual normalizes clockwise winding internally. Each accepted face becomes one model column.

## SWMM-2D section format

The following is a complete mesh. Save as [basin.2dm](../../examples/three-face/basin.2dm). Units are metres. Heights are positive upward in a local datum whose initial water surface is zero. Face area and node numbers can be read directly from the plan in @ref fvq_geometry.

@verbinclude basin.2dm

| Section | Fields from left to right | Meaning |
|---|---|---|
| `[2D_VERTICES]` | `x y z` | Vertex ID is its zero-based row position. Coordinates must be finite. The third number is a datum elevation. |
| `[2D_TRIANGLES]` | `n0 n1 n2 roughness [depth] [tag]` | Three integer vertex indices, Manning roughness, optional initial water depth in source depth units, optional region tag. |
| `[2D_QUADS]` | `n0 n1 n2 n3 roughness [depth] [tag]` | Four perimeter indices followed by the same attributes. The quad remains one face. |
| `[2D_BOUNDARY_CONDITIONS]` | `face local_edge type [param1] [param2] [group]` | Identifies an exterior edge. The two optional parameters are retained as text. Use placeholders before a group when needed. |

Separate fields by whitespace. A semicolon outside double quotes begins a comment. A quoted token can contain spaces. Use the section names as printed. A nonnumeric token immediately after roughness becomes the tag when depth is omitted. If **any** face declares depth, omitted depths on other faces become zero. Either provide positive depths consistently or explicitly set the initial stage above every bed in the composition. If all depths are omitted, the package stores an empty depth array.

Faces are indexed with all triangles first, then quads, in input order within each group. In this mesh face 0 is `[1,4,2]`, face 1 is `[4,5,2]`, and face 2 is `[0,1,2,3]`. Face areas are 50, 50 and 100 m². For a native SWMM boundary with local edge number e on a face of n vertices, the endpoints are the vertices in positions `(e+1) % n` and `(e+2) % n` in that source face. Thus face 2, local edge 3 identifies nodes 0 and 1. Use `"node_pairs":[[0,1]]` for this edge in an FVQual open-boundary operation. The native boundary row preserves the source assignment in the package. The component requires an explicit FVQual operation on each imported boundary except the exact native type `WALL`. It matches the endpoint pair in either order. The FVQual operation sets its hydraulic behavior during the run.

## SMS 2DM card format

This complete alternative describes the same geometry. Save it as [basin-sms.2dm](../../examples/three-face/basin-sms.2dm). The nonconsecutive IDs illustrate how a GIS or mesh generator can number entities independently of their solver indices.

@verbinclude basin-sms.2dm

| Card | Fields | Meaning |
|---|---|---|
| `ND` | `id x y z` | Unique integer source node ID and three coordinates. Internal indices follow node record order. |
| `E3T` | `id n0 n1 n2 [material]` | Unique face ID, three source node IDs and optional material/region tag. |
| `E4Q` | `id n0 n1 n2 n3 [material]` | Four source node IDs. A material number is retained as a tag. It supplies neither initial depth nor Manning roughness. |

The resulting `face_ids` are `["810","820","700"]`. The source edge joining nodes 10 and 20 becomes the same internal pair `[0,1]`. Use column 2 for SMS element 700. The importer supports these geometry cards and rejects unsupported SMS cards. Export geometry separately from unrelated records. Keep the SMS original for its source IDs and material assignments.

## Coordinates, units and import options

Pass a projected source CRS or explicitly specify `LOCAL` for a local Cartesian system. Project geographic longitude/latitude before import. The importer normalizes linear units and the associated projected CRS to metres. It does not infer a bathymetric datum or transform elevations between vertical datums. Use `--datum` to declare the reference for z and all later stages and port elevations. Use `--elevation-kind bed-elevation` for surveyed bed levels, or `terrain-elevation` for a terrain surface. The reservoir component rejects a terrain-labelled package at initialization. To simulate a reservoir, supply surveyed bed elevations referenced to the intended datum.

`--xy-units`, `--z-units` and `--depth-units` each accept `m` (default), `ft` (0.3048 m), or `us-survey-ft` (1200/3937 m). Specify the units of the actual numeric export. An optional native `UNITS` header must agree with the declared XY and Z units, and a `SOURCE_CRS` header is checked against the explicit CRS. A projected CRS requires a GDAL-enabled SDK. Package creation and reading require NetCDF support.

The import grammar and boundary numbering are defined in the [HydroCoupleSDK parser at the inspected revision](https://github.com/HydroCouple/HydroCoupleSDK/blob/fd1ad071cb9c5b08e81b25291417c947204697ec/src/hydrocouplesdk/io/meshpackage.cpp). FVQual then runs its own [horizontal topology checks](../../../../src/mesh/horizontalmesh.cpp). The [distributed reservoir mesh](../../../../examples/swmm_reservoir/reservoir.2dm) contains the same geometry without the native boundary annotation.
