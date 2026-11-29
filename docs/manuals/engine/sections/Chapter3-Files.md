@page fvq_engine_ch3_files CHAPTER 3 - Files and Command-Line Operation

@tableofcontents

## 3.1 Building and a First Run

FVQual builds two executables: `fvqual`, the command-line runner and mesh tools, and
`fvqual-degray`, the DeGray Lake driver (@ref fvq_engine_ch2_w2_degray). Both are installed to the
binary directory by `cmake --install`.

Build with a C++20 compiler, CMake 3.21 or newer, and HydroCoupleSDK 2.0 with its tools library. The
`macos`, `linux` and `windows` presets use vcpkg (set `VCPKG_ROOT`) and enable NetCDF
(`FVQual_USE_NETCDF=ON`), which mesh packages and UGRID files need. The `no-deps` preset turns NetCDF
off; it runs compositions on the generated rectangular basin only. Point CMake at an installed SDK
with `CMAKE_PREFIX_PATH`, or at an SDK source tree with `-DFVQual_SDK_SOURCE_DIR=<path>`
([CMakePresets.json](../../../../CMakePresets.json)).

```sh
cmake --preset macos -DCMAKE_PREFIX_PATH=/path/to/sdk-install
cmake --build build --target fvqual --parallel
build/apps/fvqual version
build/apps/fvqual run examples/reactive_transport/composition.json
```

The [reactive composition](../../../../examples/reactive_transport/composition.json) runs a generated
basin of two columns and three layers (`geometry_counts` `[2, 3]`; 20 m × 10 m × 5 m at 12 °C) for six
hours, records every 1080 s, reads the [reaction deck](../../../../examples/reactive_transport/reaction.rxn)
through `kinetics_file`, and adds a 0.001 m³/s surface inlet at 12 °C carrying 0.001 kg/m³ of `A`. The
deck converts `A` to `B` at the rate `k*A*(1+B/cref)`, with `k` and `cref` overridden by
`reaction_constants`. The run writes `output/fields.csv` and `output/run.json` beside the composition:

```text
completed 20 steps; manifest at examples/reactive_transport/output/run.json
```

The first recorded time is 1080 s and the last 21,600 s. The basin starts with 1,000 m³ and
0.2500 kg of `A` + `B`; the inlet adds 21.6 m³ and 0.0216 kg of `A`. At six hours `inventory_A` is
0.141988 kg and `inventory_B` 0.129612 kg; their sum, 0.271600 kg, is the initial mass plus the inlet
load, as a closed conversion requires.

@image html fvq_reaction.svg "Whole-basin inventories from the reactive example. The dashed line independently accounts for the initial mass and inlet load." width=720px

Read `inventory_A` and `inventory_B` for total mass. The items `A` and `B` are cell concentrations;
summing them over cells weights small cells as heavily as large ones (@ref fvq_quality_ch5_mass_accounting).

## 3.2 Command-Line Operation {#fvq_engine_ch3_cli}

```text
fvqual mesh <mesh.nc> [options]   Inspect a UGRID mesh and its sigma grid
fvqual import-mesh <input> <output.mesh.json> [metadata options]
fvqual inspect-mesh <package.mesh.json> [--report <new report.json>]
fvqual run <composition.json>     Run a composition, recording a manifest
fvqual version                    Print the version
fvqual help                       Print this message
```

| Command | Purpose | Reference |
|---|---|---|
| `run <composition>` | Run a composition of FVQual components and record results and a run manifest. | 3.2.1 |
| `import-mesh <input> <output.mesh.json> …` | Convert SWMM-2D or SMS 2DM text into a mesh package. | @ref fvq_engine_ch2_import_mesh |
| `inspect-mesh <package> [--report <file>]` | Qualify a mesh package and print the report. | @ref fvq_engine_ch2_inspect_mesh |
| `mesh <file> [options]` | Extrude a mesh through a sigma grid and screen it for steep bathymetry. | @ref fvq_engine_ch2_mesh_command |
| `version`, `--version` | Print the version (for example `0.1.0-alpha.1`). | |
| `help`, `--help`, `-h` | Print the usage above, with the options of `mesh`. | |

Exit status:

| Status | Meaning |
|---|---|
| 0 | Success. `help` and `version` always succeed. `mesh` succeeds only when no edge fails the steepness screen. |
| 1 | Any reported failure: a usage error, an unknown command or option, an input or validation error, a failed run, or a `mesh` screen that fails. The message is printed on standard error, normally as `error: <message>`. `fvqual` with no command prints the usage and exits 1. |
| 134 | Abnormal termination. Seen when a `mesh` option value is not a number (`--layers ten`, an uncaught `std::invalid_argument` from the number conversion) and when a reaction rate law exceeds the evaluator's stack (@ref fvq_engine_ch2_deck_expressions). |

### 3.2.1 `fvqual run` {#fvq_engine_ch3_run}

Purpose:
Runs a composition document whose components are FVQual instances, through the HydroCoupleSDK
time-stepped workflow, recording every numeric output after every step and finishing with a run
manifest.

Format:
```sh
fvqual run <composition.json or composition.yaml>
```

What it does, in order (`runCompositionCommand`, [apps/fvqual/runcommand.cpp](../../../../apps/fvqual/runcommand.cpp)):

1. Loads the document with the SDK model initializer, which creates one FVQual component per
   component block, carrying the block's `id`, and applies every argument (resolving `@uri` paths
   against the document's folder). A pull-driven workflow is refused.
2. Creates one CSV writer per entry of `writers`; only `"type": "csv"` is available. A relative
   writer `path` is resolved against the document's folder; folders are created.
3. Initializes, validates and prepares the workflow.
4. Repeats workflow updates until the workflow is done, up to `workflow.max_steps` (default
   1,000,000). After each update it requires every component to be at the same time and records a
   snapshot of every output that is not a string or an opaque packet.
5. Finishes the components and writers and writes the run manifest to `run.manifest` (default
   `run.json`), relative to the document's folder.
6. Prints `completed <n> steps; manifest at <path>`, where *n* is the number of workflow updates.

Remarks:
- One workflow update advances each component by one coupling interval
  (`coupling_interval_s`), the last one shortened to end at `duration_s`. So results are recorded at
  the end of each interval; there is no record at time 0.
- Paths printed and recorded are as resolved: run from the case folder, the manifest is
  `./output/run.json`.
- Outputs are overwritten on every run. Copy a case folder to keep an earlier run.
- The time of every record is the component's elapsed time in seconds; the manifest states the
  epoch (`epoch_julian_day`) that zero corresponds to.

Messages (each on standard error, exit status 1):
`usage: fvqual run <composition.json|.yaml>`; `composition failed: <message>` (document, argument or
initialization errors; component errors appear indented beneath it, for example
`  - Argument initialization failed: <message>`);
`fvqual run drives time-stepped compositions; pull-driven ones need a pulling host`;
`fvqual run couples components by time lag only: FVQual's update advances its clock, so workflow.iterations_per_group must be 1`;
`writer type "<type>" is not available in fvqual run; csv is`;
`IO thread failed to start (code <n>)`; `workflow wiring failed: <message>`;
`invalid composition: <problem>` (one line per validation problem);
`workflow error: <message>` (a component failed during a step; the SDK message names the component
but not the cause);
`fvqual run requires live FVQual components for time-stamped output`;
`components reached different times; output requires a shared time coordinate`;
`recording output: <message>` (for example `nonfinite recorded interface elevation` when the state
has become NaN); `writer error (code <n>)`;
`composition did not finish within its maximum steps`; `IO finished with error code <n>`;
`run manifest failed: <message>`.

### 3.2.2 `fvqual-degray`

The DeGray driver takes positional arguments and environment variables, reads a fixed set of W2 file
names, and writes the CSV files of 3.4.6. Its arguments, environment variables and mapping are in
@ref fvq_engine_ch2_w2_degray.

## 3.3 Files FVQual Reads {#fvq_engine_ch3_inputs}

| File | Read by | Layout | Units | Reference |
|---|---|---|---|---|
| Composition (`.json`, `.yaml`) | `fvqual run` | HydroCoupleSDK composition, schema version 1.1 | SI, per argument | @ref fvq_engine_ch2_input_file |
| SWMM-2D mesh text (`.2dm`) | `fvqual import-mesh` | Bracketed sections | declared by `--xy-units`, `--z-units`, `--depth-units` | @ref fvq_engine_ch2_mesh_swmm |
| SMS 2DM (`.2dm`) | `fvqual import-mesh` | `MESH2D`, `ND`, `E3T`, `E4Q` cards | declared | @ref fvq_engine_ch2_mesh_sms |
| Mesh package (`.mesh.json` + `.mesh.nc`) | `mesh` argument, `inspect-mesh`, `mesh` | JSON manifest and UGRID NetCDF-4 | m, positive up | @ref fvq_meshpackage |
| Raw UGRID (`.nc`) | `mesh` argument, `fvqual mesh` | UGRID-1.0 2D topology | m | @ref fvq_engine_ch2_mesh_raw_ugrid |
| Reaction deck (`.rxn`) | `kinetics_file` | Bracketed sections | per deck | @ref fvq_engine_ch2_deck_grammar |
| Air-temperature series (`.csv`, `.json`) | `met_air_temperature` | `time,value` CSV with header, or `{"times", "values"}` | days since start, °C | @ref fvq_engine_ch2_met_air |
| Recorded inflow series (`.json`) | `recorded_inflows` | `fvqual.inflow-series/1.0` | elapsed s, m³, J, kg | @ref fvq_engine_ch2_inflows |
| W2 bathymetry, time series, profile | `fvqual-degray` | W2 CSV and `.npt` | m, Julian day | @ref fvq_engine_ch2_w2 |

Operations sections (`sources`, `structures`, …) and the inline `reaction_deck` are written inside the
composition; a composition cannot load them from a separate file (@ref fvq_forcinginput).

## 3.4 Files FVQual Writes {#fvq_files}

| File | Written by | Layout | Reference |
|---|---|---|---|
| `<name>.mesh.json`, `<name>.mesh.nc` | `fvqual import-mesh` | Mesh package | @ref fvq_meshpackage |
| Qualification report (`--report`) | `fvqual inspect-mesh` | JSON, `fvqual-mesh-qualification` 1.0 | @ref fvq_engine_ch2_inspect_mesh |
| Results CSV (writer `path`) | `fvqual run` | Long format, 3.4.1 | 3.4.1 |
| `geometry_<manifest>_<n>.json` | `fvqual run`, beside the manifest | `hc.recorded-mesh/1.0`, 3.4.2 | 3.4.2 |
| Run manifest (`run.manifest`, default `run.json`) | `fvqual run` | JSON, 3.4.3 | @ref fvq_engine_ch4_manifest |
| Layered UGRID NetCDF | `LayeredUgridWriter` (library) | CF-1.11 / UGRID-1.0 with layers, 3.4.4 | 3.4.4 |
| `degray_*.csv`, `driver.json` | `fvqual-degray` | CSV and JSON, 3.4.5 | 3.4.5 |

### 3.4.1 Results CSV {#fvq_engine_ch3_csv}

Layout:
```text
time,item,index,value
1,temperature,0,17.999999733266367
1,temperature,1,14.000000034271473
```

| Column | Meaning |
|---|---|
| `time` | Elapsed time of the record, seconds since the start of the run (the manifest's `seconds_since_start`). |
| `item` | Output identifier (Chapter 4, @ref fvq_engine_ch4_items); `<component>/<item>` when two components of the run publish that id (2.1.1). |
| `index` | Element index within the item, flattened row-major over its dimensions. |
| `value` | The value, written with 17 significant digits, in the item's units. |

Remarks:
- One row per element per item per record. Items appear in the order the component declares them;
  every record repeats every item.
- `index` by item shape: for a layered item (dimensions `faces`, `layers`) it is
  `face * layer_count + layer`, layer 0 at the surface; for a column item (`columns`) it is the face
  index; for a basin total (`settings`) it is 0.
- Items whose id starts `__hc_interfaces_` hold the elevations (m) of the layer interfaces of the
  vertical coordinate, shape faces × (layers + 1), index `face * (layer_count + 1) + k` with *k* = 0
  at the surface. The suffix is the hexadecimal UTF-8 of `<component id>/<item id>` of the layered
  output that published it (`7265736572766f69722f74656d7065726174757265` is `reservoir/temperature`).
  The manifest refers to these rows from each layered item's `geometry.vertical`; they are not
  listed as results of their own.
- String outputs (`accepted_transfer_id`) are not written.

Example:
A Python fragment that prints the final surface-to-bed temperature profile of face 0 from a results
CSV (three layers):

```python
import csv
from pathlib import Path

with Path("output/fields.csv").open() as stream:
    rows = list(csv.DictReader(stream))
end = max(float(row["time"]) for row in rows)
profile = {int(r["index"]): float(r["value"]) for r in rows
           if float(r["time"]) == end and r["item"] == "temperature"}
print(end, [profile[k] for k in range(3)])
```

For face *f* use indices `f * layer_count` to `f * layer_count + layer_count − 1`. A value at a fixed
depth needs the interface elevations of the same record, because sigma layers move with the surface.

### 3.4.2 Recorded geometry (`geometry_<manifest>_<n>.json`) {#fvq_engine_ch3_geometry}

`fvqual run` writes one geometry file per mesh, next to the manifest, named after the manifest's file
name without its extension and a counter (`geometry_run_0.json` beside `run.json`), and refers to it
from every spatial result. It lets a reader draw and georeference results without the original mesh.
Running again with the same manifest overwrites the file; another manifest in the folder keeps its
own.

| Key | Contents |
|---|---|
| `schema` | `hc.recorded-mesh/1.0` |
| `node_x`, `node_y`, `node_z` | Node coordinates and elevations (m). |
| `face_offsets`, `face_nodes` | Unpadded face connectivity, counterclockwise. |
| `edge_nodes` | Edge endpoints, two per edge, in FVQual edge order. |
| `reference` | `authority`, `id`, `text` (WKT of the horizontal reference), `units`, `vertical_authority`, `vertical_id`, `vertical_text` (WKT of the vertical datum), `vertical_units`. A package with `LOCAL` gives a local Cartesian WKT; the generated basin gives `LOCAL` and the datum `FVQual synthetic rectangular bed`; a raw UGRID mesh gives none. |

Example (three-face case):

```text
{"edge_nodes":[1,4,4,2,2,1,4,5,5,2,0,1,2,3,3,0],"face_nodes":[1,4,2,4,5,2,0,1,2,3],"face_offsets":[0,3,6,10],"node_x":[0.0,10.0,10.0,0.0,20.0,20.0],"node_y":[0.0,0.0,10.0,10.0,0.0,10.0],"node_z":[-5.0,-5.0,-5.0,-5.0,-5.0,-5.0],"reference":{"authority":"","id":0,"text":"LOCAL_CS[\"Local Cartesian mesh\",LOCAL_DATUM[\"Local\",0],UNIT[\"metre\",1],AXIS[\"Easting\",EAST],AXIS[\"Northing\",NORTH]]","units":0,"vertical_authority":"","vertical_id":0,"vertical_text":"VERT_CS[\"synthetic-bed\",VERT_DATUM[\"synthetic-bed\",2005],UNIT[\"metre\",1],AXIS[\"Up\",UP]]","vertical_units":0},"schema":"hc.recorded-mesh/1.0"}
```

### 3.4.3 Run manifest

The run manifest (`run.json` by default) records what ran, with which inputs, how it ended, and where
each result is. Its layout is in Chapter 4 (@ref fvq_engine_ch4_manifest). A later composition can
reopen the results through a component block in execution mode `open` that names the manifest.

### 3.4.4 Layered UGRID NetCDF (library writer) {#fvq_engine_ch3_layered_ugrid}

`LayeredUgridWriter` ([src/io/layeredugridwriter.cpp](../../../../src/io/layeredugridwriter.cpp)) writes
layered face fields as CF-1.11 / UGRID-1.0 NetCDF-4 that UGRID tools (xugrid, ugrid-checks) read. It
is an `IOutputWriter` for a host that drives the SDK IO thread itself; `fvqual run` does not offer
it (its only writer type is `csv`). A host registers each layered field (`addLayeredField`) and column
field (`addColumnField`) before `initialize`, and names the column field holding the free surface
(`setSurfaceFieldId`, default `eta`).

| Item | Shape | Contents |
|---|---|---|
| `mesh2d` | scalar int | Topology: `cf_role = "mesh_topology"`, `topology_dimension = 2`, `node_coordinates` (x, y and, with elevations, z), `face_node_connectivity = "mesh2d_face_nodes"`, `long_name`. Global attributes `Conventions = "CF-1.11 UGRID-1.0"`, `title = "FVQual layered output"`, `source = "FVQual"`. |
| `mesh2d_node_x`, `mesh2d_node_y`, `mesh2d_node_z` | `mesh2d_nNodes` | Coordinates (m, `standard_name` `projection_x_coordinate` and `projection_y_coordinate`); z (m, `standard_name = "altitude"`, `positive = "up"`) when the mesh has elevations. |
| `mesh2d_face_nodes` | `mesh2d_nFaces` × `mesh2d_nMaxFaceNodes`, int64 | Connectivity, `long_name`, int64 `start_index = 0`, fill −1. |
| `mesh2d_layer_sigma` | `mesh2d_nLayers` | CF sigma at layer centers, 0 to −1 (`standard_name = "ocean_sigma_coordinate"`, `formula_terms = "sigma: mesh2d_layer_sigma eta: <surface field> depth: mesh2d_depth"`, `computed_standard_name = "altitude"`, `positive = "up"`). |
| `mesh2d_interface_sigma` | `mesh2d_nInterfaces` | CF sigma at the interfaces: the negated FVQual interfaces. |
| `mesh2d_depth` | `mesh2d_nFaces` | Bed depth below datum (m, positive down): the negated bed elevation. |
| `time` | unlimited | Modified Julian days (`units = "days since 1858-11-17 00:00:00"`, `calendar = "standard"`): each snapshot's Julian day (the SDK convention) less 2400000.5, exactly. CF-1.11 allows no Julian-day epoch; the SDK result readers return Julian days. |
| each layered field | `time` × `mesh2d_nFaces` × `mesh2d_nLayers` | Double, deflate level 4, `mesh`, `location = "face"`, `coordinates = "mesh2d_layer_sigma"`, optional `units` and `standard_name`; `units_metadata = "temperature: on_scale"` when the units are degC or K. |
| each column field | `time` × `mesh2d_nFaces` | Double, deflate level 4, `mesh`, `location = "face"`, optional `units` and `standard_name`; `units_metadata` as for layered fields. |

Remarks:
- The CF formula \f$ z(t,k,f) = \eta(t,f) + \sigma_k\,(d_f + \eta(t,f)) \f$ reconstructs cell
  elevations from the uniform sigma map. FVQual's minimum-layer-thickness adjustment
  (@ref fvq_engine_ch2_mesh_sigma) is not representable in it: in a column where a layer's nominal
  thickness falls below 0.05 m (for uniform layers, a depth below `layer_count` × 0.05 m) the
  written sigma differs from the model's layers.
- Snapshot times must be Julian days, as everywhere in the SDK; the writer stores each less
  2400000.5. A host on FVQual's clock passes `epoch_julian_day + t / 86400` for elapsed seconds `t`.
- `ugrid-checks` (UGRID-1.0 conformance) finds no problems in the file. CF checkers that report the
  `cf_role` values `mesh_topology` and `face_node_connectivity` as invalid apply CF's
  discrete-sampling rule; CF-1.11 incorporates UGRID-1.0 and admits them (§1.6, §5.9).

Messages (from `errorMessage()`; NetCDF failures read `<stage>: <NetCDF error text>`, for example
`defining dimensions: …`):
`layered writer needs at least two sigma interfaces`;
`bed elevation array has <n> entries; expected one per face (<m>)`;
`the CF sigma formula needs a free-surface column field named '<id>'; register it with addColumnField() or call setSurfaceFieldId()`;
`writer was not initialized`; `snapshot is missing registered field '<id>'`;
`field '<id>' has <n> values; expected <m>`;
`field '<id>' must be Float64 (staging conversion is not implemented yet)`;
`closing the file: <NetCDF error text>`.

### 3.4.5 DeGray driver outputs {#fvq_engine_ch3_degray_outputs}

`fvqual-degray` writes into its output directory:

| File | One row per | Columns |
|---|---|---|
| `degray_daily.csv` | report (the start, then every day, and the end day) | `jday`, `surface_temperature_C`, `bottom_temperature_C`, `thermocline_depth_m`, `surface_elevation_m`, `volume_m3`, `heat_content_J`, `equilibrium_C`, `air_temperature_C`, `shortwave_W_m2`, `water_expected_m3`, `water_independent_residual_m3`, `source_heat_in_independent_J`, `source_heat_out_audit_J` |
| `degray_profiles.csv` | report × layer of the deepest dam column | `jday`, `layer`, `depth_m`, `elevation_m`, `temperature_C` |
| `degray_field.csv` | report × column × layer | `jday`, `column`, `layer`, `top_m`, `bottom_m`, `temperature_C` |
| `degray_final_profile.csv` | layer at the end | `depth_m`, `elevation_m`, `temperature_C` |
| `degray_mesh.csv` | face node (written once) | `column`, `node_index`, `x`, `y` |
| `degray_budgets.csv` | report | `jday` and every `budget_*` item of @ref fvq_engine_ch4_budgets for water and heat, sorted by name |
| `degray_momentum.csv` | report | `jday` and the cumulative vertical momentum audit: wind and bed impulses (kg·m/s), residuals, wind work, bed, viscous and implicit dissipation (J), mode impulse and energy, maximum residuals |
| `degray_trace.csv` | internal step (with `FVQUAL_TRACE_COLUMN`) | Step diagnostics of one column |
| `degray_heat_transport.csv` | report (with `FVQUAL_HEAT_AUDIT=1`) | Per-cell heat-transport audit |
| `driver.json` | run | Settings and summary: start and end day, columns, layers, dam column, outlet placement and elevation, maximum step, steps, wind stress, closure, hypsography, mixing switches, heat-residual maxima, clocks and scope notes |

Example (`degray_daily.csv` of the tiny W2 case of @ref fvq_engine_ch2_w2_degray):

```text
jday,surface_temperature_C,bottom_temperature_C,thermocline_depth_m,surface_elevation_m,volume_m3,heat_content_J,equilibrium_C,air_temperature_C,shortwave_W_m2,water_expected_m3,water_independent_residual_m3,source_heat_in_independent_J,source_heat_out_audit_J
64.5,14.943750000000009,11,1.4124999999999943,72,574500.00000000081,31772076024609.418,32.180658410626322,13,626.2923604187489,574500.00000000081,0,0,0
64.510000000000005,14.98348797626665,11.008500433444359,1.4122251712508245,71.998900685003292,574500.0000000099,31806399780286.809,31.669781310147336,13.013888888888914,626.09663295788107,574500.00000000081,9.0803951025009155e-09,79567487999.940201,93345467493.228363
```
