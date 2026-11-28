@page fvq_geometry Prepare the domain and initial state

- @subpage fvq_meshtext — write a SWMM-2D or SMS file, select units and interpret source IDs.
- @subpage fvq_meshpackage — inspect the JSON fields, NetCDF layout, faces, edges and vertical cell indices.
- @subpage fvq_meshcase — import a complete mesh, run a boundary inflow and check storage and tracer mass by hand.

## From survey or mesh to water columns

Bring a horizontal mesh of the receiving waterbody, elevations in a known vertical datum, an initial water level in that datum, and initial temperature or constituent profiles. Identify tributaries, open edges, control structures and observation sites in the same coordinate system before assigning them to cells. FVQual's example starts with an existing mesh. Watershed delineation and runoff generation belong upstream of this reservoir calculation.

The [example input](../../../../examples/swmm_reservoir/reservoir.2dm) represents a 20 m × 10 m basin with a flat bed at −5 m. Run the import once per new output package. Keep the generated JSON and its NetCDF companion together.

~~~sh
build/apps/fvqual import-mesh examples/swmm_reservoir/reservoir.2dm \
  examples/swmm_reservoir/reservoir.mesh.json \
  --crs LOCAL --datum synthetic-bed --elevation-kind bed-elevation
build/apps/fvqual inspect-mesh examples/swmm_reservoir/reservoir.mesh.json
build/apps/fvqual mesh examples/swmm_reservoir/reservoir.mesh.nc --layers 3 --surface 0
~~~

Use `LOCAL` only when local coordinates are intentional. For survey data, supply the projected CRS, datum and source units. The importer distinguishes `bed-elevation` and `terrain-elevation`. An urban terrain surface can locate an outfall while still giving the wrong submerged storage. If a package already exists, inspect and reuse it or import to a new name and update the composition URI.

The fixture's inspection should report six nodes, three faces, two triangles, one quad, six exterior edges, a single boundary loop and 200 m² of plan area. Check domain count, loops and areas against the waterbody outline. A hole can represent an island. The report's `geometry_valid` concerns topology and geometry. Establish reservoir suitability by checking depth, storage versus stage, connected wet columns and resolution against independent information.

@image html fvq_domain.svg "Mixed-cell reservoir and its initial layered section. The edge, inlet and pump correspond to the scheduled operations example." width=820px

## Place the initial state

For @ref fvq_operations, the mesh URI supplies the horizontal geometry and `geometry_counts` requests three layers. Initial surface elevation is 0 m in this case. Supply `initial_temperature_c` as a uniform value, a surface-to-bed layer profile, or face-major cell values. Here `[22, 16, 12]` assigns the same stratified profile to every column. With the example's constant plan area, the initial volume is 200 m² × 5 m = 1,000 m³.

Column, node and cell indices serve different purposes. A source identifies a horizontal column. An open boundary identifies an exterior edge by its two endpoint node indices. A layered output identifies a cell by `column * layer_count + layer`, with layer zero at the surface. Keep the mesh's face order with every forcing mapping and result. For a field profile sampled at fixed elevation, use the saved interface elevations at that output time. A fixed layer index follows the changing surface.
