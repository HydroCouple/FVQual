@page fvq_engine_ch2_input_file CHAPTER 2 - Input File Reference

@tableofcontents

This chapter describes every input FVQual reads: the composition document that `fvqual run`
executes, the arguments of the FVQual component inside it, and the files those arguments name. It
is a reference. Chapter 1 (@ref fvq_engine_ch1_conceptual_model) explains what the model computes,
Chapter 3 (@ref fvq_engine_ch3_files) the command line and the files a run writes, and Appendix A
(@ref fvq_engine_appendix_a_messages) every message the inputs can raise.

An FVQual input set is one composition document plus the files it references. Only the composition
is required: a component block with no arguments runs the default rectangular basin. Everything
else is optional and is named from the composition by an argument.

| Input | Format | Named by | Read by | Section |
| --- | --- | --- | --- | --- |
| Composition document | JSON, or YAML (`.yaml`, `.yml`) | the `fvqual run` command line | the SDK's `ModelInitializer`, then the component | 2.1 |
| Component arguments | JSON values inside the composition, or files they reference with `@uri` | `components[].arguments` | `FVQualComponent` and its argument classes | 2.2 |
| Horizontal mesh | mesh package (`*.mesh.json` manifest and its UGRID NetCDF companion) or a UGRID NetCDF file; SWMM-2D and SMS 2DM text converted by `fvqual import-mesh` | `mesh` | the SDK mesh readers and `HorizontalMesh` | 2.3 |
| Vertical grid | interface list | `layer_count`, `sigma_interfaces` | `SigmaSpec`, `LayeredMesh` | 2.2, 2.3 |
| Weather and open boundaries | operations sections; an air-temperature series in JSON or CSV | `meteorology`, `open_boundaries`, `met_air_temperature` | `configureOperations`, the SDK time-series argument | 2.4 |
| Reservoir operations | operations sections | `sources`, `structures`, `outlet_groups`, `internal_transfers` | `configureOperations` | 2.5 |
| Reaction deck | text deck (`*.rxn`) or inline text | `kinetics_file`, `reaction_deck` | `ReactionFile` | 2.6 |
| Recorded inflows | interval series JSON (`fvqual.inflow-series/1.0`) | `recorded_inflows` | `RecordedInflowArgument` | 2.7 |
| Live inflows | interval packets (`hydrocouple.integrated-inflow/1.0`) from a donor component | the `integrated_inflows` input | `FVQualComponent::applyLiveInflow` | 2.7 |
| CE-QUAL-W2 bathymetry, profiles and time series | W2 bathymetry CSV (`bth1.csv`) and `.npt` files | the `fvqual-degray` command line | `W2Bathymetry`, `W2VerticalProfile`, `W2TimeSeries` | 2.8 |

The sections follow that order. Section 2.1 covers what is common to every input: the blocks of
the composition, the value forms an argument accepts, units, defaults and how relative paths
resolve. Section 2.2 gives one entry per component argument and input. Sections 2.3 to 2.8 describe
the files and structured sections those arguments carry.

Each entry has the same parts. **Purpose** says what the input controls and when it is needed.
**Format** shows the JSON, YAML or file grammar the parser accepts. **Parameters** lists each value
with its type, units, default, valid range and whether it is required. **Remarks** give
interactions with other inputs, what is ignored, and common mistakes. **Example** shows a fragment
or a complete case from `docs/manuals/examples`, each of which runs as a test. **Messages** lists
the errors the input can raise, as printed.

## 2.1 General Instructions

FVQual runs from a composition document, the HydroCouple SDK's description of a set of model
components, their arguments, their connections, the workflow that drives them and the writers that
record them. The command

```sh
fvqual run <composition.json | composition.yaml>
```

reads the document, builds one FVQual component for each component block, applies the arguments,
runs the time-stepped workflow, writes the requested CSV files and finishes with a run manifest.
The SDK defines the document: the chapter "Composition document reference" of the
[HydroCouple SDK manual](https://www.hydrocouple.org/HydroCoupleSDK/) lists every field. This section
documents the parts FVQual uses and what `fvqual run` does with each of them
([apps/fvqual/runcommand.cpp](../../../../apps/fvqual/runcommand.cpp), `runCompositionCommand`).

The smallest useful document names one component and asks for a CSV file and a manifest. Every
argument then takes its default: a 1,000 m by 200 m basin, 20 m deep, at 10 °C, ten columns of ten
layers, run for one day in hourly exchanges.

@verbinclude args-minimal/case.json

```text
fvqual run case.json
completed 24 steps; manifest at ./output/run.json
```

### 2.1.1 The composition document {#fvq_engine_ch2_composition}

Purpose:
Names the FVQual instances to build, gives each its argument values, and says how the run is
driven and recorded.

Format:
A JSON object (or the equivalent YAML mapping) with these top-level blocks. Keys the SDK parser does
not know are ignored.

```json
{
  "schema_version": "1.1",
  "metadata":    { "id": "...", "caption": "..." },
  "components":  [ { "id": "basin", "info": {"component_info_id": "fvqual.component"},
                     "arguments": { "<argument id>": <payload>, ... } } ],
  "connections": [ ],
  "workflow":    { "strategy": "time_stepped", "max_steps": 0 },
  "writers":     [ { "type": "csv", "path": "output/results.csv" } ],
  "run":         { "manifest": "output/run.json" }
}
```

Parameters:

| Key | Type | Units | Default | Valid values | Required | Meaning for FVQual |
| --- | --- | --- | --- | --- | --- | --- |
| `schema_version` | string | | "1.0" | "1" before the first period | no | Specification version. A number is refused (`"schema_version" must be a string (e.g. "1.0")`). FVQual behaves the same under 1.0 and 1.1. |
| `metadata` | object of strings | | empty | `id`, `caption`, `description`, `author`, `created`, `sdk_version`, `interface_version` | no | Provenance, copied into the run manifest. Not read by FVQual. |
| `components[]` | array of objects | | | at least one block for a run | yes | One FVQual instance per block, in document order. |
| `components[].id` | string | | | unique in the document | yes | Instance identifier. The component, its run-manifest entry and its messages carry this id. |
| `components[].caption` | string | | "" | | no | Display name; carried only. |
| `components[].info.component_info_id` | string | | "" | `fvqual.component` | no | The identifier of FVQual's component information (`FVQualComponentInfo`). Hosts that load components from libraries use it to pick FVQual; `fvqual run` does not read it, because it builds an FVQual component for every block. |
| `components[].info.library` | string | | "" | path | no | Library path for hosts that load plugins. Not read by `fvqual run`. |
| `components[].execution.mode` | string | | "run" | "run" | no | "open" makes the SDK substitute a component that serves recorded results, which `fvqual run` refuses (`fvqual run requires live FVQual components for time-stamped output`). The SDK refuses "resume" as not implemented. |
| `components[].arguments` | object | | {} | argument ids of 2.2 | no | Argument id to payload. Each key must be an argument of the FVQual component; payload forms are in 2.1.3. |
| `connections[]` | array | | [] | | no | Output-to-input links. Under `fvqual run` every block is an FVQual component, so a link can only join two FVQual components; the inputs FVQual offers are `air_temperature` and `integrated_inflows` (2.2, 2.7). Coupling to another model needs a host that loads that model. |
| `workflow.strategy` | string | | "none" | "none", "time_stepped" | no | `fvqual run` drives "none" and "time_stepped" the same way, with the SDK's `TimeSteppedWorkflow`. "pull_driven" is refused. |
| `workflow.max_steps` | integer | steps | 0 | ≥ 0 | no | Cap on workflow steps; 0 means 1,000,000. A run that reaches the cap fails. |
| `workflow.id` | string | | "workflow" | any | no | The id of the workflow that `fvqual run` builds. No message or output names it. |
| `workflow.iterations_per_group` | integer | sweeps | 1 | 1 | no | `fvqual run` couples components by time lag only, because FVQual's update advances its clock; any other value is refused (the `msg-iterations-per-group` case runs it). |
| `workflow.trigger` | | | | | no | Parsed by the SDK; not read by `fvqual run`. |
| `writers[].type` | string | | | "csv" | yes, per writer | Only CSV writers are available in `fvqual run`. |
| `writers[].path` | string | | | non-empty | yes, per writer | Destination file. Relative paths resolve against the composition's directory; missing parent directories are created. Chapter 3 (@ref fvq_engine_ch3_files) describes the file. |
| `run.manifest` | string | | "run.json" | path | no | Where the run manifest is written when the run completes, relative to the composition's directory. |

Remarks:
- `fvqual run` runs one or more FVQual components on one clock. After every workflow step all of
  them must stand at the same elapsed time, or the run stops with
  `components reached different times; output requires a shared time coordinate`. Give every
  component the same `coupling_interval_s` and `duration_s`.
- When two FVQual components in one document publish the same output id (`eta`, `temperature`,
  ...), the CSV writer names their rows `<component>/<item>` (`a/temperature`, `b/temperature`),
  and the manifest gives each its own entry, so each series reopens on its own. An output id that
  only one component publishes keeps its bare name.
- Each workflow step advances every component by one coupling interval (`coupling_interval_s`; the
  last interval ends exactly at `duration_s`), or by one interval of a recorded or live inflow
  series (2.7). A 100 s run with a 30 s interval records at 30, 60, 90 and 100 s.
- The SDK applies a component's arguments in the order of their ids sorted as strings, not in
  document order. FVQual reads them together when the component initializes, so the order does
  not change the result.

Example:
@ref fvq_engine_arg_geometry_counts "2.2.1" and the examples listed under each argument show
complete documents; the `args-minimal` case above is the smallest.

Messages:
`usage: fvqual run <composition.json|.yaml>`; `composition failed: <message>` for any document,
argument or initialization error (Appendix A.2 and A.3); `invalid composition: <problem>`;
`workflow error: <message>`; `writer type "<type>" is not available in fvqual run; csv is`;
`fvqual run drives time-stepped compositions; pull-driven ones need a pulling host`;
`fvqual run couples components by time lag only: FVQual's update advances its clock, so workflow.iterations_per_group must be 1`;
`composition did not finish within its maximum steps`; `run manifest failed: <message>`.

### 2.1.2 JSON and YAML {#fvq_engine_ch2_json_yaml}

Purpose:
Lets the same composition be written in JSON or in YAML.

Format:
A file whose extension is `.yaml` or `.yml` is read as YAML and converted to JSON before the SDK
parses it; any other extension is read as JSON. One schema governs both, and FVQual's arguments
only ever see JSON.

Remarks:
- The YAML conversion types each scalar by trying, in order, boolean, 64-bit integer,
  floating-point number and string. Quotes do not make a scalar a string. `schema_version: "1.1"`
  therefore becomes the number 1.1 and the document is refused with
  `"schema_version" must be a string (e.g. "1.0")`. Leave `schema_version` out of a YAML document
  (it then reads as "1.0", which FVQual treats the same way) or write a value that is not a
  number, such as `1.1.0`.
- The same rule turns values that look like numbers or booleans (`001`, `yes`, `on`) into numbers
  or booleans, so `id: 001` is refused with
  `Every components[] entry must be an object with a string "id"`. Choose component ids that start
  with a letter. Mapping keys, such as the species names of `conservative_species`, always stay
  strings.
- `@` cannot start a plain YAML scalar. Quote the reference key: `{"@uri": geometry.json}`.
- JSON numbers are finite: `1e999` fails to parse, so a non-finite value cannot enter through a
  composition.

Example:
The `args-yaml` case is a YAML composition whose geometry slots and species come from JSON files.
It also shows a named override (`duration_s`) replacing a geometry slot from the file.

@verbinclude args-yaml/case.yaml

@verbinclude args-yaml/geometry.json

@verbinclude args-yaml/species.json

```text
fvqual run case.yaml
completed 2 steps; manifest at ./output/run.json
```

Messages:
`composition failed: Cannot open composition document: <path>`;
`composition failed: JSON parse error: <parser message>`;
`composition failed: YAML parse error in <path>: <parser message>`;
`composition failed: "schema_version" must be a string (e.g. "1.0")`.

### 2.1.3 Argument value forms {#fvq_engine_ch2_value_forms}

Purpose:
Says what a payload in `components[].arguments` may look like for each kind of FVQual argument.

Format:
The SDK hands every payload to the argument's own reader, which decides what it accepts. FVQual's
arguments fall into seven kinds:

| Kind | Arguments | Accepted payloads |
| --- | --- | --- |
| Numeric array | `geometry_counts`, `geometry_values`, `layer_count`, `sigma_interfaces`, `duration_s`, `coupling_interval_s`, `maximum_time_step_s`, `horizontal_diffusivity_m2_s`, `coriolis_parameter_s_inv`, `horizontal_viscosity_m2_s`, `neutral_viscosity_m2_s`, `background_viscosity_m2_s`, `background_diffusivity_m2_s`, `convective_mixing_m2_s`, `epoch_julian_day`, `initial_surface_elevation_m`, `initial_temperature_c`, `initial_velocity_x_m_s`, `initial_velocity_y_m_s`, `conditional_species_derivatives` | `{"values": [v0, v1, ...]}`; a bare array `[v0, v1, ...]`; `{"@uri": "file.json"}` naming a file that holds either form; a binary sidecar `{"@ref": ...}` written by the SDK |
| Identifier map | `conservative_species`, `reaction_constants` | `{"name": value, ...}`; `{"identifiers": ["a", "b"], "values": [1, 2]}`; `{"@uri": "file.json"}` naming a file that holds either form |
| File reference | `kinetics_file`, `recorded_inflows` | `{"@uri": "path"}`; `{"values": ["path"]}`; `["path"]` |
| Operations section | `meteorology`, `sources`, `structures`, `outlet_groups`, `open_boundaries`, `internal_transfers`, `reaction_deck`, `timeseries` | `{"schema": "fvqual.operations/1.0", "section": "<argument id>", "value": <value>}` inline, with exactly these three keys; or `{"@uri": "file.json"}` naming a file that holds that wrapper or the bare `value` |
| Text | `salinity_species`, `vertical_mixing_closure` | `"k-epsilon"` (a JSON string) or `{"values": ["k-epsilon"]}` |
| Calendar text | `start_datetime`, `end_datetime` | `"2001-09-01T00:00:00Z"` (a JSON string) or `{"values": ["2001-09-01 00:00:00"]}` |
| Mesh | `mesh` | `{"@uri": "basin.mesh.json"}` or `{"@uri": "basin.nc"}`; a binding `{"@from": {...}}` |
| Time series | `met_air_temperature` | `{"times": [...], "values": [...]}`; `{"@uri": "air.csv"}` or `{"@uri": "air.json"}` |
| Binding | any argument | `{"@from": {"component": "<id>", "output": "<output id>"}}` |

Remarks:
- **Lengths.** A numeric array takes the length of the payload. The component checks the length
  when it initializes (each entry in 2.2 gives the shapes it accepts), so a wrong length fails
  there, not when the payload is read.
- **Integers.** In an integer argument (`geometry_counts`, `layer_count`,
  `conditional_species_derivatives`) a fractional value is truncated toward zero, so 3.7 layers
  become 3. A string is refused with the JSON library's text
  (`[json.exception.type_error.302] type must be number, but is string`). A bare number without an
  array is refused (`Expected JSON array of values`).
- **Identifier maps.** The identifiers come from the payload. In the object form they are stored
  in sorted order; the parallel-array form keeps the listed order. An identifier map replaces any
  earlier value of the argument as a whole.
- **`@uri`.** A payload object with an `@uri` key is a reference: the argument reads the named file
  instead, and other keys in the object are ignored. A relative path is rebased on the
  composition's directory before FVQual sees it (2.1.5). The file must hold what the inline
  payload would: a numeric argument's file holds `{"values": [...]}` or an array; an identifier
  map's file holds the object form. A `file:` URI names a local file; any other scheme needs a URI
  resolver installed by the host, which `fvqual run` does not install (`No resolver is installed
  for '<scheme>' URIs, so this argument cannot read <uri>`).
- **Operations sections inline or from a file.** The eight operations arguments check the
  `fvqual.operations/1.0` wrapper on an inline payload; a bare value inline is refused with
  `expected fvqual.operations/1.0 with matching section and value`. A `{"@uri": "sources.json"}`
  payload reads the file, which may hold the wrapper or the bare `value` (the section is the
  argument it was given to); the argument then serializes inline. Sections 2.4 to 2.6 describe each
  `value`; 2.4.5 describes `timeseries`, whose rows name files for schedules and weather records.
- **`@from` bindings.** The SDK runs the provider component to completion and hands its named
  output to the argument. Under `fvqual run` the provider is another FVQual component, so a binding
  is useful only between FVQual instances (for example one instance's published mesh).

Example:
The fragment below gives the same three values in each numeric form; `geometry.json` holds
`{"values": [300, 60, 8, 11, 3600, 86400]}` as in the `args-yaml` case.

```json
"layer_count":        {"values": [3]},
"geometry_counts":    [3, 2],
"geometry_values":    {"@uri": "geometry.json"},
"conservative_species": {"dye": 0.25, "salt_tracer": 0.01},
"reaction_constants": {"identifiers": ["k"], "values": [0.0002]},
"kinetics_file":      {"@uri": "deck.rxn"}
```

Messages:
`composition failed: Component "<id>", argument "<argument>": <message>`, where the message is the
argument reader's, for example `Expected JSON array of values`, `Expected JSON object`,
`identifiers/values must be arrays of equal length`, `Cannot open file: <path>` or a JSON library
message. Appendix A.3 lists FVQual's own readers' messages.

### 2.1.4 Units, defaults and optional arguments {#fvq_engine_ch2_units}

Purpose:
States the unit system of every input and how an omitted argument is filled.

Remarks:
- Every quantity is SI. Lengths and elevations are in m, areas in m², volumes in m³, velocities in
  m/s, discharges in m³/s, diffusivities in m²/s, temperatures in °C, concentrations of
  conservative and inflow species in kg/m³, masses in kg and heat in J relative to 0 °C. Reaction
  decks declare their own concentration units per species (2.6).
- Times are elapsed seconds from the start of the run, with two exceptions: `met_air_temperature`
  samples are elapsed days, and `epoch_julian_day` is the Julian day of the start (UTC). The CSV
  writer records time in seconds since the start. Calendar text enters in two places only:
  `start_datetime` and `end_datetime` (2.2.24), which set `epoch_julian_day` and `duration_s`, and
  the files of the `timeseries` section (2.4.5), whose dates, W2 Julian days or elapsed times are
  converted to the model clock when they are read.
- Heat converts to temperature with the reference density 1,000 kg/m³ and the heat capacity
  4,186 J/(kg·K): 1 m³ of water at 12 °C carries 1 × 1000 × 4186 × 12 = 50,232,000 J.
- Elevations are in the vertical datum of the bed. The generated basin has its bed at
  −`geometry_values[2]` and its initial surface at 0 m; an imported mesh carries its own datum
  (2.3).
- Every argument is optional. An omitted argument takes the default given in its entry in 2.2.
  The named scalar arguments (`duration_s`, `coupling_interval_s`, `layer_count`, ...) override
  the matching slot of `geometry_values` or `geometry_counts` only when they are supplied, so a
  composition written with the slot arrays alone keeps its meaning.
- Mesh indices (columns, faces, nodes) are zero-based in every input.

### 2.1.5 Relative paths {#fvq_engine_ch2_paths}

Purpose:
Says where a relative file name is looked for.

Parameters:

| Reference | Relative to | Resolved by |
| --- | --- | --- |
| `@uri` in any argument payload | the composition's directory | the SDK (`ModelInitializer`), before the argument reads it |
| A path in the `values` or bare-array form of `kinetics_file` or `recorded_inflows`, and `file` in a `timeseries` row | the component's reference directory: the composition's directory under `fvqual run`, else the host's, else the working directory | the component |
| The UGRID companion named inside a mesh package manifest | the manifest's directory | the SDK mesh-package reader (2.3) |
| `writers[].path`, `run.manifest` | the composition's directory | `fvqual run` |
| `components[].execution.results`, sidecar `@ref` files | the composition's directory | the SDK |

Remarks:
- Use `@uri` for every file reference an argument accepts in that form. `fvqual run` gives every
  component the composition's directory as its reference directory, so the `values` form and
  `timeseries` files also resolve against it from any working directory; a host that sets no
  reference directory resolves them against its working directory.
- Absolute paths and `file:` URIs are used as given.
- Keep a case's files in one folder with their relative layout, so the case runs from any working
  directory and can be moved as a whole.

### 2.1.6 What fvqual run does {#fvq_engine_ch2_run}

The order of the run explains where each kind of message appears (Appendix A.1 shows the full
text of each prefix).

1. **Read.** The document is read as JSON or YAML (2.1.2).
2. **Parse.** The SDK checks the blocks' structure: types, required keys, enumerated spellings,
   unique component ids, declared connection endpoints and binding cycles.
3. **Resolve and check ids.** Each component block gets a new FVQual component with the block's
   id. Every key in `arguments` must be one of its argument ids (2.2).
4. **Apply arguments.** Each payload goes to its argument's reader (2.1.3). Readers that load a
   file do so now: `recorded_inflows` reads and checks its series here. A failure names the
   component and the argument.
5. **Initialize.** The component reads all arguments together: the geometry slots and their named
   overrides, the vertical grid, the initial-state shapes, the deck, the species, the mesh package
   and its boundary mapping. It collects every configuration problem it finds and reports them in
   one message joined by "; ". It then builds a private copy of itself and prepares it (builds the
   meshes, initializes the solver, configures the operations, compiles the reactions, applies the
   mesh roughness and configures derivatives), so errors of all these stages also appear here, with
   the stage named (`configuring reservoir operations: ...`, `compiling kinetics: ...`).
6. **Validate and prepare.** The workflow validates each component again
   (`invalid composition: component '<id>': <problem>`) and prepares it.
7. **Step.** Each step advances every component by one interval and records every numeric output
   to the CSV writers. A component that fails during a step stops the run with
   `workflow error: component '<id>' failed during update`, followed by the component's reason, `error [<id>]: advancing the solver: <message>`
   (Appendix A.1). Warnings print as `warning [<id>]: <message>` when they are raised.
8. **Finish.** After the last interval the writers close and the run manifest is written. The
   command prints `completed <n> steps; manifest at <path>` and exits 0. Every failure exits 1.

## 2.2 Component Arguments {#fvq_engine_ch2_arguments}

The FVQual component (`FVQualComponent`,
[src/component/fvqualcomponent.cpp](../../../../src/component/fvqualcomponent.cpp)) declares 38
arguments and two inputs. Arguments are set once, from `components[].arguments` in the
composition, before the component initializes; inputs receive values from another component
during the run. All of them are optional. This section gives one entry per argument and input;
the eight operations sections have short entries here and full ones in 2.4 to 2.6.

Messages appear in one of three places. A message raised while a payload is read is printed as
`composition failed: Component "<id>", argument "<argument>": <message>`. A message raised while
the component initializes is printed as

```text
composition failed: Component "<id>" failed to reach Initialized after initialize()
  - Argument initialization failed: <message>
```

and a message raised during a step is printed after
`workflow error: component '<id>' failed during update` as `error [<id>]: <message>`. Each entry
below says which applies. Appendix A.3 (@ref fvq_engine_msg_component) lists the messages with their causes.

### 2.2.1 Summary of arguments and inputs {#fvq_inputs}

| Id | Kind | Default | Units | Entry |
| --- | --- | --- | --- | --- |
| `geometry_counts` | integer array [2] | [10, 10] | count | @ref fvq_engine_arg_geometry_counts "2.2.2" |
| `geometry_values` | number array [6] | [1000, 200, 20, 10, 3600, 86400] | m, m, m, °C, s, s | @ref fvq_engine_arg_geometry_values "2.2.3" |
| `mesh` | mesh reference | generated basin | | @ref fvq_engine_arg_mesh "2.2.4" |
| `layer_count` | integer array [1] | `geometry_counts[1]` | count | @ref fvq_engine_arg_layer_count "2.2.5" |
| `sigma_interfaces` | number array | uniform layers | 1 | @ref fvq_engine_arg_sigma_interfaces "2.2.6" |
| `duration_s` | number array [1] | `geometry_values[5]` | s | @ref fvq_engine_arg_duration_s "2.2.7" |
| `coupling_interval_s` | number array [1] | `geometry_values[4]` | s | @ref fvq_engine_arg_coupling_interval_s "2.2.8" |
| `maximum_time_step_s` | number array [1] | 300 | s | @ref fvq_engine_arg_maximum_time_step_s "2.2.9" |
| `horizontal_diffusivity_m2_s` | number array [1] | 0 | m²/s | @ref fvq_engine_arg_horizontal_diffusivity_m2_s "2.2.10" |
| `coriolis_parameter_s_inv`, `horizontal_viscosity_m2_s`, `neutral_viscosity_m2_s`, `background_viscosity_m2_s`, `background_diffusivity_m2_s`, `convective_mixing_m2_s` | number array [1] each | 0, 0, 10⁻², 10⁻⁶, 10⁻⁷, 0.1 | 1/s, then m²/s | @ref fvq_engine_arg_hydrodynamics "2.2.25" |
| `salinity_species`, `vertical_mixing_closure` | text | none (fresh water); `richardson` | kg/m³ (salinity) | @ref fvq_engine_arg_salinity_closure "2.2.26" |
| `epoch_julian_day` | number array [1] | 2440587.5 | day | @ref fvq_engine_arg_epoch_julian_day "2.2.11" |
| `initial_surface_elevation_m` | number array [1 or faces] | 0, or bed plus package depth | m | @ref fvq_engine_arg_initial_surface_elevation_m "2.2.12" |
| `initial_temperature_c` | number array [1, layers or cells] | `geometry_values[3]` | °C | @ref fvq_engine_arg_initial_temperature_c "2.2.13" |
| `initial_velocity_x_m_s`, `initial_velocity_y_m_s` | number array [1 or cells] | 0 | m/s | @ref fvq_engine_arg_initial_velocity "2.2.14" |
| `conservative_species` | identifier map | none | kg/m³ | @ref fvq_engine_arg_conservative_species "2.2.15" |
| `kinetics_file` | file reference | none | | @ref fvq_engine_arg_kinetics_file "2.2.16" |
| `reaction_constants` | identifier map | the deck's values | deck units | @ref fvq_engine_arg_reaction_constants "2.2.17" |
| `conditional_species_derivatives` | integer array [1] | 0 | flag | @ref fvq_engine_arg_conditional_species_derivatives "2.2.18" |
| `met_air_temperature` | time series | none | day, °C | @ref fvq_engine_arg_met_air_temperature "2.2.19" |
| `recorded_inflows` | file reference | none | | 2.2.20, @ref fvq_engine_arg_recorded_inflows "2.7.1" |
| `meteorology`, `sources`, `structures`, `outlet_groups`, `open_boundaries`, `internal_transfers`, `reaction_deck`, `timeseries` | operations sections | empty | | @ref fvq_engine_arg_operations "2.2.21" |
| `start_datetime`, `end_datetime` | calendar text | none | UTC | @ref fvq_engine_arg_calendar "2.2.24" |
| `air_temperature` (input) | number per column | 0 | °C | @ref fvq_engine_arg_air_temperature "2.2.22" |
| `integrated_inflows` (input) | one string packet | none | | 2.2.23, @ref fvq_engine_arg_integrated_inflows "2.7.4" |

The two slot arrays `geometry_counts` and `geometry_values` are the original form of the
configuration. The named arguments `layer_count`, `duration_s` and `coupling_interval_s` override
their slots when supplied; a composition may use either form. The outputs the component publishes
(layered fields, column fields, inventories and budgets) are described in Chapter 4
(@ref fvq_engine_ch4_reports).

### 2.2.2 Argument: `geometry_counts` {#fvq_engine_arg_geometry_counts}

Purpose:
Sets the number of columns of the generated rectangular basin and the default number of layers.

Format:
```json
"geometry_counts": {"values": [columns, layers]}
```

Parameters:

| Slot | Constant | Name | Type | Units | Default | Valid range | Read by | Overridden by |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | `kColumns` | columns | integer | count | 10 | ≥ 1 | `readGeometryArguments`; the generated basin in `prepare` and `createOutputs` | the face count of `mesh` |
| 1 | `kLayers` | layers | integer | count | 10 | ≥ 1 | `readGeometryArguments`; the sigma specification in `readReservoirArguments` | `layer_count`, `sigma_interfaces` |

Remarks:
- The array must hold exactly two values.
- Without `mesh`, FVQual generates one row of `columns` rectangular faces along x, each
  `length / columns` long and `width` wide (`geometry_values` slots 0 and 1). Column 0 is at
  x = 0. The nodes are numbered along the lower edge (y = 0) first, then along the upper edge
  (y = width): node(i, j) = j × (columns + 1) + i. The west end is the node pair
  [0, columns + 1] and the east end [columns, 2 × columns + 1]; use these pairs in
  `open_boundaries` (2.4). All exterior edges are walls unless a boundary opens them.
- With `mesh`, the columns are the mesh's faces and slot 0 is ignored.
- Layers are numbered from the surface: layer 0 is at the surface and layer L − 1 at the bed.

Example:
`"geometry_counts": {"values": [2, 3]}` gives two columns of three layers, six cells
(`args-initial-state`, 2.2.13).

Messages (initialization): `geometry_counts needs two values and geometry_values needs six`;
`column count must be at least 1`; `layer count must be at least 1`.

### 2.2.3 Argument: `geometry_values` {#fvq_engine_arg_geometry_values}

Purpose:
Sets the dimensions of the generated basin, the initial temperature and the run's clock.

Format:
```json
"geometry_values": {"values": [length, width, depth, temperature, interval, duration]}
```

Parameters:

| Slot | Constant | Name | Type | Units | Default | Valid range | Read by | Overridden by |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | `kLength` | basin length | number | m | 1000 | > 0 | the generated basin (`rectangularBasin`) | ignored with `mesh`, but still checked |
| 1 | `kWidth` | basin width | number | m | 200 | > 0 | the generated basin | ignored with `mesh`, but still checked |
| 2 | `kDepth` | basin depth | number | m | 20 | > 0 | the bed elevation, −depth, of the generated basin and of a mesh without node elevations (`prepare`, `createOutputs`) | node elevations of `mesh` |
| 3 | `kInitialTemperature` | initial temperature | number | °C | 10 | finite | the temperature species' initial value (`registerConfiguredSpecies`) and the default of `initial_temperature_c` | `initial_temperature_c` |
| 4 | `kCouplingInterval` | coupling interval | number | s | 3600 | > 0, ≤ duration | the step length in `update` and `nextDateTimeJulianDay` | `coupling_interval_s` |
| 5 | `kEndTime` | duration | number | s | 86400 | > 0 | the simulation period, the end test in `update`, the recorded-inflow horizon check | `duration_s` |

Remarks:
- The array must hold exactly six values. The argument declares no units because its slots mix
  them; the units above are the ones FVQual reads.
- All six slots are checked even when `mesh` supplies the geometry, so leave the defaults in place
  rather than zeros.
- The generated basin's bed is flat at −depth and its initial surface at 0 m, so the initial water
  depth equals slot 2.
- A non-finite temperature cannot be written in JSON, so `initial temperature must be finite`
  arises only from a host that sets the slot directly.

Example:
`"geometry_values": {"values": [200, 50, 6, 12, 1, 2]}` is a 200 m by 50 m basin, 6 m deep, at
12 °C, run for 2 s in 1 s exchanges.

Messages (initialization): `geometry_counts needs two values and geometry_values needs six`;
`basin length must be positive`; `basin width must be positive`; `basin depth must be positive`;
`initial temperature must be finite`; `coupling interval must be positive`;
`end time must be positive`;
`coupling interval exceeds the end time, so the run would finish before its first exchange`.
Problems are reported together, joined by "; ".

### 2.2.4 Argument: `mesh` {#fvq_engine_arg_mesh}

Purpose:
Supplies the horizontal mesh: its faces become the columns and its node elevations the bed.

Format:
```json
"mesh": {"@uri": "basin.mesh.json"}
"mesh": {"@uri": "basin.nc"}
"mesh": {"@from": {"component": "<provider id>", "output": "<mesh output id>"}}
```

Parameters:

| Item | Type | Required | Meaning |
| --- | --- | --- | --- |
| `@uri` | path | one of the two | A mesh package manifest (extension `.json`, read with its UGRID companion) or a UGRID NetCDF file (any other extension). |
| `@from` | binding | one of the two | Another component's mesh output, adopted when that component has run. |

Remarks:
- The SDK's mesh argument (`PolyhedralSurfaceArgument`) reads the file; FVQual then builds its
  horizontal mesh from it. Section 2.3 (@ref fvq_engine_ch2_meshes) describes the files, the
  checks and `fvqual import-mesh`.
- A mesh is never written inline and remote URIs are not read.
- The column count becomes the number of faces; `geometry_counts[0]` is ignored.
- The bed of each face is the mean elevation of its nodes. A mesh without node elevations uses
  −`geometry_values[2]` everywhere.
- A mesh package must declare `bed-elevation` as its elevation kind. Its initial depths, when
  present, set the default initial surface (bed plus depth); its roughness values replace the
  default Manning coefficient.
- Every non-wall boundary the package declares must be mapped by an `open_boundaries` row whose
  `node_pairs` contain the boundary's two nodes in either order (2.4.4); a wall needs no mapping.

Example:
The three-face case in 2.3.7 (@ref fvq_meshcase) imports a mesh and runs it.

Messages: `A mesh is never inlined into a document; pass {"@uri": "<mesh file>"} or bind the
argument with @from` and `Remote UGRID meshes ("<uri>") are not yet supported; pass a local file or
bind the argument to a mesh-producing component` (payload);
`FVQual reservoir mesh requires declared bed elevations, not terrain`;
`imported boundary '<type>' needs an explicit FVQual boundary mapping`;
`mesh exceeds FVQual component column index range`;
`building the horizontal mesh: <message>`; `applying mesh roughness: <message>` (initialization).

### 2.2.5 Argument: `layer_count` {#fvq_engine_arg_layer_count}

Purpose:
Sets the number of sigma layers in every column.

Format:
```json
"layer_count": {"values": [3]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| layers | integer | count | `geometry_counts[1]` (10) | ≥ 1 | no | Layers per column. |

Remarks:
- Supplied, it replaces `geometry_counts[1]`. Without `sigma_interfaces` the layers have equal
  thickness (fraction 1/L of the depth each).
- With `sigma_interfaces`, the interface count must be `layer_count` + 1. Without `layer_count`,
  `sigma_interfaces` alone sets the number of layers.
- A fractional value is truncated (3.7 gives 3 layers).

Messages (initialization): `layer_count requires one value`; `layer count must be at least 1`;
`layer_count disagrees with sigma_interfaces`.

### 2.2.6 Argument: `sigma_interfaces` {#fvq_engine_arg_sigma_interfaces}

Purpose:
Places the layer interfaces as fractions of the local water depth, for layers of unequal
thickness.

Format:
```json
"sigma_interfaces": {"values": [0, 0.2, 0.5, 1]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| σ₀ … σ_L | number | fraction of depth | uniform, σₖ = k/L | σ₀ = 0, σ_L = 1, strictly increasing, at least two values | no | Interface k lies σₖ × depth below the surface. |

Remarks:
- The first value is the surface and must be exactly 0; the last is the bed and must be exactly 1.
- Layer k is (σₖ₊₁ − σₖ) × depth thick, recomputed as the surface moves. In the example, a 6 m
  column has layers 1.2 m, 1.8 m and 3.0 m thick.
- FVQual keeps every layer at least 0.05 m thick: a thinner layer is raised to 0.05 m and the
  others give up the difference in proportion to their excess; a column shallower than
  L × 0.05 m is split into equal layers. The limit is fixed in the component.
- Section 2.3.6 (@ref fvq_engine_ch2_mesh_sigma) describes the vertical grid and its indexing.

Example:
The `args-initial-state` case (2.2.13) uses these interfaces; the cell volumes it records at 1 s
are 6,019, 9,028 and 15,047 m³ in column 0, in the ratio 0.2 : 0.3 : 0.5.

Messages (initialization): `explicit layering needs at least 2 interfaces`;
`sigma distribution must span [0, 1] exactly`;
`sigma distribution must be strictly increasing (violated at interface <k>)`;
`layer_count disagrees with sigma_interfaces`.

### 2.2.7 Argument: `duration_s` {#fvq_engine_arg_duration_s}

Purpose:
Sets the length of the run.

Format:
```json
"duration_s": {"values": [86400]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| duration | number | s | `geometry_values[5]` (86400) | > 0 | no | Elapsed time at which the component reports Done. |

Remarks:
- Supplied, it replaces `geometry_values[5]`.
- The simulation period the component publishes starts at `epoch_julian_day` and lasts
  duration / 86400 days.
- With `recorded_inflows` the last interval of the series must end at the duration; with
  `integrated_inflows` the donor's simulation period must last as long.

Messages (initialization): `duration_s requires one finite value`; `end time must be positive`;
`coupling interval exceeds the end time, so the run would finish before its first exchange`;
`inflow series horizon must equal the configured end time`.

### 2.2.8 Argument: `coupling_interval_s` {#fvq_engine_arg_coupling_interval_s}

Purpose:
Sets the exchange interval: how far one workflow step advances the component, and therefore how
often its outputs are published and recorded.

Format:
```json
"coupling_interval_s": {"values": [3600]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| interval | number | s | `geometry_values[4]` (3600) | > 0 and ≤ `duration_s` | no | Elapsed time covered by one update. |

Remarks:
- Supplied, it replaces `geometry_values[4]`.
- Each update advances by min(interval, duration − t), so the last interval ends exactly at the
  duration. Inside an interval the solver takes internal steps no longer than
  `maximum_time_step_s`.
- Air temperature from `met_air_temperature` or the `air_temperature` input is sampled once at the
  start of each interval and held through it.
- With `recorded_inflows` or `integrated_inflows`, each update covers one inflow interval instead,
  and the coupling interval only has to pass its checks.

Messages (initialization): `coupling_interval_s requires one finite value`;
`coupling interval must be positive`;
`coupling interval exceeds the end time, so the run would finish before its first exchange`.

### 2.2.9 Argument: `maximum_time_step_s` {#fvq_engine_arg_maximum_time_step_s}

Purpose:
Caps the internal time step of the solver.

Format:
```json
"maximum_time_step_s": {"values": [300]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| Δt_max | number | s | 300 | ≥ 0.001 | no | Ceiling on each internal step (the solver option `maxTimeStep`). |

Remarks:
- The solver chooses each internal step from its stability limits and never exceeds this value or
  the time left in the interval; the floor is 0.001 s. The hydrodynamics reference describes the
  step control (@ref fvq_hydrodynamics_reference_manual).
- Lower it for a fine mesh or for short exchange intervals; the three-face and initial-state
  examples use 0.1 s and 0.5 s.

Messages (initialization): `maximum_time_step_s requires one finite value`;
`diffusivity must be nonnegative and maximum time step must not be less than the minimum` (raised when the
value is below 0.001 s).

### 2.2.10 Argument: `horizontal_diffusivity_m2_s` {#fvq_engine_arg_horizontal_diffusivity_m2_s}

Purpose:
Sets a constant horizontal eddy diffusivity for temperature and every transported species.

Format:
```json
"horizontal_diffusivity_m2_s": {"values": [0.5]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| K_h | number | m²/s | 0 | ≥ 0 | no | Diffusivity across mesh edges (the solver option `horizontalDiffusivity`). |

Remarks:
- Zero, the default, leaves horizontal mixing to advection alone.
- `conditional_species_derivatives` = 1 requires zero.

Messages (initialization): `horizontal_diffusivity_m2_s requires one finite value`;
`diffusivity must be nonnegative and maximum time step must not be less than the minimum`.

### 2.2.11 Argument: `epoch_julian_day` {#fvq_engine_arg_epoch_julian_day}

Purpose:
Places the run's elapsed-time clock on the calendar, for coupling and for hosts that display
dates.

Format:
```json
"epoch_julian_day": {"values": [2461041.5]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| epoch | number | Julian day (UTC) | 2440587.5 (1970-01-01T00:00Z) | finite | no | Calendar instant of elapsed time 0. |

Remarks:
- The component's current time is epoch + t / 86400 and its simulation period starts at the epoch.
  2461041.5 is 2026-01-01T00:00Z.
- Every FVQual input in a composition is timed in elapsed seconds (or elapsed days for
  `met_air_temperature`), so the epoch does not shift any schedule, series or inflow frame, and
  FVQual does not compute solar position from it.
- With `integrated_inflows`, the donor's simulation period must start at the same Julian day
  (within 10⁻¹⁰ day) and every packet must carry it (2.7.4).

Messages (initialization): `epoch_julian_day requires one value`;
`model epoch and horizon must be finite Julian days`;
`Donor and receiver must have the same physical epoch and exchange horizon`.

### 2.2.12 Argument: `initial_surface_elevation_m` {#fvq_engine_arg_initial_surface_elevation_m}

Purpose:
Sets the initial water-surface elevation of each column.

Format:
```json
"initial_surface_elevation_m": {"values": [0.0]}
"initial_surface_elevation_m": {"values": [eta_0, eta_1, ..., eta_(F-1)]}
```

Parameters:

| Shape | Units | Default | Valid range | Meaning |
| --- | --- | --- | --- | --- |
| 1 value | m | 0 m, or bed + initial depth when the mesh package carries initial depths | above the bed of every column | One elevation for every column. |
| F values (one per column) | m | | above the bed of the column | Elevation of column c at index c, in mesh face order. |

Remarks:
- Elevations are in the vertical datum of the bed; on the generated basin the bed is at
  −`geometry_values[2]`.
- Every column must start wet: the surface must lie strictly above the bed. FVQual does not start
  from dry columns.

Messages (initialization): `initial_surface_elevation_m has an incompatible shape`;
`initial_surface_elevation_m must be finite`;
`initial water surface must lie above bed in every face`; from the layered mesh,
`building the layered mesh: <message>`.

### 2.2.13 Argument: `initial_temperature_c` {#fvq_engine_arg_initial_temperature_c}

Purpose:
Sets the initial water temperature, uniform, as a vertical profile or cell by cell.

Format:
```json
"initial_temperature_c": {"values": [12]}
"initial_temperature_c": {"values": [T_layer0, ..., T_layer(L-1)]}
"initial_temperature_c": {"values": [T_cell0, ..., T_cell(F*L-1)]}
```

Parameters:

| Shape | Units | Default | Meaning |
| --- | --- | --- | --- |
| 1 value | °C | `geometry_values[3]` (10 °C) | Every cell. |
| L values (one per layer) | °C | | Profile from the surface (index 0) to the bed (index L − 1), applied to every column. |
| F × L values (one per cell) | °C | | Face-major cells: the value for column c, layer k is at index c × L + k. |

Remarks:
- With one column, the profile and the cell form coincide.
- Profile values follow the layers, not depths: in columns of different depth the same layer index
  sits at different elevations.
- Any other length is refused.

Example:
The `args-initial-state` case uses each shape once: one surface elevation per face, a three-layer
temperature profile and a velocity per cell, on two columns of three uneven layers.

@verbinclude args-initial-state/case.json

At the first record (1 s) the profile 20, 14, 8 °C appears in both columns. Column 0 keeps its
initial velocities, each about 0.001 m/s lower, and column 1, which started at rest, has begun to
move as the 2 cm surface step relaxes:

```text
1,temperature,0,19.999756268645523
1,temperature,1,13.999553239086156
1,temperature,2,8.000000083983295
1,temperature,3,19.999999658519627
1,temperature,4,14.000391896372387
1,temperature,5,8.0001315283330428
1,eta,0,0.018739667010060579
1,eta,1,0.0012603329899389948
1,velocity_x,0,0.029031698532476467
1,velocity_x,1,0.019032538449260828
1,velocity_x,2,0.0090329370835026228
1,velocity_x,3,0.0015517158411110874
1,velocity_x,4,0.0015506471006940204
1,velocity_x,5,0.0015495464800099946
```

Messages (initialization): `initial_temperature_c has an incompatible shape`;
`initial_temperature_c must be finite`. The `msg-initial-shape` case gives four values to a
three-layer, two-column basin:

@verbinclude msg-initial-shape/case.json

```text
fvqual run case.json
exit 1
composition failed: Component "basin" failed to reach Initialized after initialize()
  - Argument initialization failed: initial_temperature_c has an incompatible shape
```

### 2.2.14 Arguments: `initial_velocity_x_m_s` and `initial_velocity_y_m_s` {#fvq_engine_arg_initial_velocity}

Purpose:
Set the initial horizontal velocity components of each cell.

Format:
```json
"initial_velocity_x_m_s": {"values": [0.1]}
"initial_velocity_y_m_s": {"values": [u_cell0, ..., u_cell(F*L-1)]}
```

Parameters:

| Shape | Units | Default | Meaning |
| --- | --- | --- | --- |
| 1 value | m/s | 0 | Every cell. |
| F × L values | m/s | | Face-major cells, index c × L + k. |

Remarks:
- The components are along the mesh's x and y axes.
- There is no profile form: L values are refused unless L equals 1 or F × L.
- Each column's thickness-weighted mean is the initial depth-averaged velocity of the external mode,
  so a uniform initial flow keeps its speed; the layers' departures from that mean are the initial
  shear.
- A velocity that is not in balance with the surface slope adjusts within the first steps.

Messages (initialization): `initial_velocity_x_m_s has an incompatible shape`,
`initial_velocity_y_m_s has an incompatible shape`; `initial_velocity_x_m_s must be finite`,
`initial_velocity_y_m_s must be finite`.

### 2.2.15 Argument: `conservative_species` {#fvq_engine_arg_conservative_species}

Purpose:
Declares transported constituents that only advect and mix, with their initial concentration.

Format:
```json
"conservative_species": {"tracer": 0.002, "dye": 0}
"conservative_species": {"identifiers": ["tracer", "dye"], "values": [0.002, 0]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| identifier | string | | | letters, digits, `_` and `-`; not reserved | yes, per entry | Species id; it names the species' outputs and is the key in operations `concentrations` and inflow `species_mass_kg`. |
| value | number | kg/m³ | | ≥ 0 | yes, per entry | Uniform initial concentration. |

Remarks:
- Each species is registered with units kg/m³ and published as a layered field named by its id,
  with `inventory_<id>` and `accepted_<id>` in kg and the budget terms `budget_<id>_...`
  (Chapter 4).
- Reserved names: `temperature`, `eta`, `water_depth`, `velocity_x`, `velocity_y`, `cell_volume`,
  `water_volume`, `heat_inventory`, `accepted_water`, `accepted_heat`, and any name that starts
  with `__`, `inventory_`, `accepted_` or `budget_`.
- Ids are case-sensitive and must be unique across the reaction deck, the inflow series and this
  argument. A species already declared by the deck or the series is not repeated here.
- The initial concentration is uniform; sources, boundaries and inflows change it during the run.

Example:
The `args-species` case (2.2.18) declares `dye` at 0.5 kg/m³; its inventory stays at 4,000 kg in
the 8,000 m³ basin.

Messages (initialization):
`invalid conservative species identifier or initial concentration: <id>`;
`species '<id>' is already registered`.

### 2.2.16 Argument: `kinetics_file` {#fvq_engine_arg_kinetics_file}

Purpose:
Names the reaction deck: the species, constants, rate laws, settling and light terms of a reactive
run.

Format:
```json
"kinetics_file": {"@uri": "deck.rxn"}
"kinetics_file": {"values": ["deck.rxn"]}
```

Parameters:

| Name | Type | Default | Required | Meaning |
| --- | --- | --- | --- | --- |
| reference | path or URI | none (no kinetics) | no | The deck file. An empty string means no deck. |

Remarks:
- Section 2.6.1 (@ref fvq_engine_deck_kinetics_file) is the deck-side entry and 2.6.3
  (@ref fvq_engine_ch2_deck_grammar) the deck grammar.
- The deck is read and parsed when the component initializes, so a syntax error names the file and
  line before anything is built. Its species are registered before the inflow-series and
  conservative species.
- Prefer `@uri`: the SDK resolves it against the composition's directory. A path in the `values`
  form is used as written, which under `fvqual run` means relative to the working directory
  (2.1.5).
- `kinetics_file` and an inline `reaction_deck` section exclude each other.
- Each deck species is published as a layered field in its declared units. Species in `kg/m3`,
  `mg/L`, `g/m3`, `ug/L` or `mg/m3` also get `inventory_<id>` and `accepted_<id>` in kg; a species
  in any other unit is published as declared, with its dimensions marked undeclared. Every
  `inventory_<id>` is the solver's inventory, the one the budget terms of Chapter 4 use. A
  `BENTHIC` species is areal, so it has budget terms but no `inventory_<id>`. (The
  component also publishes an age species in `days`, but no composition input declares one.)
- The argument writes itself back to a composition as `{"@uri": ...}`.

Example:
@verbinclude args-species/deck.rxn

Messages: `kinetics_file requires one reaction-deck reference` (payload);
`Cannot open file: <path>`; `<path>:<line>: <message>` for deck errors (Appendix A.6);
`choose an inline reaction deck or kinetics_file, not both`;
`configuring kinetics: <message>`; `compiling kinetics: <message>` (initialization).

### 2.2.17 Argument: `reaction_constants` {#fvq_engine_arg_reaction_constants}

Purpose:
Overrides constants of the reaction deck without editing it, and names the parameters the
derivatives are taken with respect to.

Format:
```json
"reaction_constants": {"k": 0.0002, "cref": 0.001}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| identifier | string | | | a constant of the deck's `[CONSTANTS]` | yes, per entry | Constant to override. |
| value | number | the deck's units for that constant | the deck's value | finite | yes, per entry | Replacement value. |

Remarks:
- Section 2.6.6 (@ref fvq_engine_deck_constants) is the deck-side entry.
- Checked when the solver is prepared. A name that is not a deck constant fails; a run without a
  deck therefore accepts only an empty map.
- After preparation the argument lists every deck constant with its value in effect. The values
  are applied to the reaction network at the start of every update, so a host may change them
  between updates (for example in a calibration loop) without reinitializing; changing the set of
  names requires reinitialization.
- With `conditional_species_derivatives` = 1 these constants are the differentiable arguments.

Example:
The `args-species` case doubles the deck's `k` from 0.0001 to 0.0002 1/s; the recorded inventory of
`A` falls from 8 kg to 8 × e^(−0.0002 × 600) = 7.095 kg in the first 600 s.

Messages: `configuring derivatives: reaction_constants names must exist in the deck and values must
be finite` (initialization); `reaction_constants identifiers changed; reinitialize the component`
and `reaction constant must be finite` (step).

### 2.2.18 Argument: `conditional_species_derivatives` {#fvq_engine_arg_conditional_species_derivatives}

Purpose:
Switches on derivatives of the species fields with respect to their initial values and the
reaction constants, conditional on the hydraulics, mixing, geometry and inflows of each step.

Format:
```json
"conditional_species_derivatives": {"values": [1]}
```

Parameters:

| Value | Meaning |
| --- | --- |
| 0 (default) | No derivatives; scalars are advected with the default flux-corrected MUSCL scheme. |
| 1 | Upwind advection; each update records a trace of the species steps, and the component offers Jacobian-vector and vector-Jacobian products of that update. |

Remarks:
- Value 1 changes the result: it replaces the flux-corrected MUSCL advection of every scalar,
  temperature included, with first-order upwind, which is more diffusive.
- The trace covers species other than temperature, salinity and age. It requires at least one such
  species, zero `horizontal_diffusivity_m2_s`, no settling, no `internal_transfers`, no
  `open_boundaries`, no light-dependent (self-shading) rate laws and no rate law for temperature,
  salinity or age. Sources, structures and recorded or live inflows are allowed.
- Each update records at most 10,000 internal steps.
- Temperature, momentum and any coupled donor's gradients are excluded: the derivatives hold the
  flow field fixed. Chapter 5 (@ref fvq_engine_ch5_derivatives) describes the products and how a
  host requests them; `fvqual run` records values only.

Example:
@verbinclude args-species/case.json

```text
600,inventory_A,0,7.0953634936479242
600,inventory_B,0,0.90463650635207493
600,inventory_dye,0,3999.9999999999995
1800,inventory_A,0,5.5814106083574258
1800,inventory_B,0,2.4185893916425707
```

Messages: `conditional_species_derivatives needs one value: 0 or 1` (initialization); from the
trace, prefixed `configuring derivatives: `,
`reactive trace needs at least one pollutant or MSX species`,
`reactive trace requires upwind, zero horizontal diffusion, no settling, transfers, open boundaries or self-shading`,
`reactive trace refuses temperature, salinity or age rate laws`,
`reactive trace requires finite concentrations`,
`reactive trace requires wet positive-volume cells` (initialization); during a step,
`reactive trace step limit reached` (Appendix A.9).

### 2.2.19 Argument: `met_air_temperature` {#fvq_engine_arg_met_air_temperature}

Purpose:
Gives a whole-run air-temperature record and switches the surface heat budget on.

Format:
```json
"met_air_temperature": {"times": [0, 0.5, 1], "values": [10, 20, 15]}
"met_air_temperature": {"@uri": "air.csv"}
```

Parameters:

| Name | Type | Units | Valid range | Meaning |
| --- | --- | --- | --- | --- |
| `times` | number array | days since the start of the run | strictly increasing, covering the run | Sample times on the model clock, not Julian days. |
| `values` | number array | °C | one per time | Air temperature. |

Remarks:
- Section 2.4.3 (@ref fvq_engine_ch2_met_air) describes the series, its CSV form and the weather
  defaults it implies.
- The component samples the series once at the start of each coupling interval, interpolating
  linearly, and applies it to every column for the interval. It must cover the run, day 0 to
  `duration_s` / 86400: a shorter series (without a wired `air_temperature` input) is refused while
  the composition loads (the `msg-met-short` case).
- A wired `air_temperature` input takes precedence over the series; the `meteorology` section
  excludes both.

Messages: `Expected JSON object with "times" and "values" arrays`;
`times/values must have equal length`; `Failed to load CSV file: <path>` (payload);
`Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`;
`met_air_temperature covers days <first> to <last>; it must cover the run, day 0 to <end>`
(initialization).

### 2.2.20 Argument: `recorded_inflows`

A file reference, `{"@uri": "inflow_series.json"}`, to a series of integrated inflow intervals.
The file is read and checked when the payload is applied. Section 2.7.1
(@ref fvq_engine_arg_recorded_inflows) is the full entry and 2.7.2 the file format.

### 2.2.21 Operations section arguments {#fvq_engine_arg_operations}

Eight arguments carry structured operations sections. Each payload is the same wrapper:

```json
"<section>": {"schema": "fvqual.operations/1.0", "section": "<section>", "value": <value>}
```

The wrapper must have exactly these three keys, `section` must equal the argument id, and `value`
must have the shape below. The payload is inline only (2.1.3). Messages from the wrapper are
`expected fvqual.operations/1.0 with matching section and value`,
`incorrect operation value shape` and `operations require JSON or a local JSON file` (payload); the
contents are checked when the component initializes (`configuring reservoir operations: <message>`,
Appendix A.5). Section 2.4.1 (@ref fvq_forcinginput) describes the wrapper and schedules.

#### Section: `meteorology`
`value`: an object; default `{}` (no weather operations). Weather variables, uniform or per column,
with schedules and exchange coefficients. Excludes `met_air_temperature` and a wired
`air_temperature` input. Full entry: 2.4.2 (@ref fvq_engine_ch2_meteorology).

#### Section: `open_boundaries`
`value`: an array of boundary rows; default `[]`. Opens exterior mesh edges to inflow, a stage or
free outflow; also maps a mesh package's declared boundaries. Full entry: 2.4.4
(@ref fvq_engine_ch2_ob).

#### Section: `sources`
`value`: an array of source rows; default `[]`. Point inflows and withdrawals in a column with a
placement. Full entry: 2.5.2 (@ref fvq_engine_ch2_sources).

#### Section: `structures`
`value`: an array of structure rows; default `[]`. Weirs, orifices, pipes and pumps with rating and
control. Full entry: 2.5.3 (@ref fvq_engine_ch2_structures).

#### Section: `outlet_groups`
`value`: an array of group rows; default `[]`. Outlets sharing one demand. Full entry: 2.5.4
(@ref fvq_engine_ch2_outlet_groups).

#### Section: `internal_transfers`
`value`: an array of transfer rows; default `[]`. Water moved from one column to another.
Excludes `conditional_species_derivatives` = 1. Full entry: 2.5.5 (@ref fvq_engine_ch2_transfers).

#### Section: `reaction_deck`
`value`: a string holding a complete reaction deck; default `""` (none). The inline alternative to
`kinetics_file`; deck errors name the source `reaction_deck` and the line. Full entry: 2.6.2
(@ref fvq_engine_deck_inline).

#### Section: `timeseries`
Files that hold forcing and boundary series, named by id and used by the `schedule` of any
operation and by the meteorology `records` (@ref fvq_engine_ch2_timeseries "2.4.5").

### 2.2.22 Input: `air_temperature` {#fvq_engine_arg_air_temperature}

Purpose:
Receives air temperature per column from another component, for a coupled run in which an
atmospheric or land-surface component provides the field.

Format:
An exchange input, wired with a `connections[]` entry whose `to` names
`{"component": "<FVQual id>", "input": "air_temperature"}`. It has one value per column (dimension
`columns`), in °C.

Parameters:

| Name | Type | Units | Default | Meaning |
| --- | --- | --- | --- | --- |
| T_air[c] | number per column | °C | 0 | Air temperature over column c, in mesh face order. |

Remarks:
- The input is used only while the surface heat budget is on and no `meteorology` section is
  given. In a composition the heat budget is switched on by `met_air_temperature`; the wired input
  then replaces the series' value column by column.
- The values are read at the start of each coupling interval and held through it. A value set the
  input cannot apply (wrong length, a mesh without columns) is skipped with the warning
  `air temperature input ignored: <message>`, kept in the component's error list; `fvqual run`
  prints it as `warning [<id>]: air temperature input ignored: <message>`.
- A checkpoint saves the input's values with the rest of the state.

Messages: `Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`
(preparation); the warning above (step).

### 2.2.23 Input: `integrated_inflows`

An exchange input for one string packet per interval (`hydrocouple.integrated-inflow/1.0`) from
a donor component that has already debited the water, heat and species it hands over. It excludes
`recorded_inflows`. Section 2.7.4 (@ref fvq_engine_arg_integrated_inflows) is the full entry.

### 2.2.24 Arguments: `start_datetime` and `end_datetime` {#fvq_engine_arg_calendar}

Purpose:
Anchor the model clock in calendar time without computing a Julian day by hand.

Format:
```json
"start_datetime": "2001-09-01T00:00:00Z",
"end_datetime":   "2002-09-01T00:00:00Z"
```

Parameters:

| Name | Type | Default | Required | Meaning |
| --- | --- | --- | --- | --- |
| `start_datetime` | calendar text | none | no | The instant of elapsed 0. Sets `epoch_julian_day`, replacing any value given for it. |
| `end_datetime` | calendar text | none | no (needs `start_datetime`) | The instant the run ends. Sets `duration_s`; may not be combined with an explicit `duration_s`. |

Remarks:
- Accepted spellings: `YYYY-MM-DD`, `YYYY-MM-DD HH:MM[:SS]`, `YYYY-MM-DDTHH:MM[:SS]`, each with an
  optional zone `Z`, `+HH:MM` or `-HH:MM`; and `MM/DD/YYYY[ HH:MM[:SS]]`. Without a zone the text is
  UTC. SWMM dates are UTC wall clock with no daylight saving, so a SWMM deck's dates can be copied.
- A JSON string or the `{"values": ["..."]}` form are both accepted.
- The duration is rounded to the millisecond. The `geometry_values` end-time slot still applies
  when neither `end_datetime` nor `duration_s` is given.

Example:
The `forcing-series-files` example (2.4.5) runs one hour from 2001-09-01 00:00 UTC.

Messages:
`start_datetime '<text>' is not calendar text (YYYY-MM-DD HH:MM:SS or MM/DD/YYYY HH:MM:SS, UTC unless a zone is given)`;
`end_datetime '<text>' is not calendar text (...)`; `end_datetime needs start_datetime`;
`end_datetime must be after start_datetime`; `give end_datetime or duration_s, not both`.

### 2.2.25 Arguments: hydrodynamic coefficients {#fvq_engine_arg_hydrodynamics}

Purpose:
Set the Coriolis parameter, the horizontal eddy viscosity of momentum and the coefficients of the
Richardson-number vertical-mixing closure. Each defaults to the solver's compiled value, so a
composition that omits them runs as before.

Format:
```json
"coriolis_parameter_s_inv":    {"values": [9.37e-5]},
"horizontal_viscosity_m2_s":   {"values": [0.5]},
"neutral_viscosity_m2_s":      {"values": [0.005]},
"background_viscosity_m2_s":   {"values": [1.0e-6]},
"background_diffusivity_m2_s": {"values": [1.0e-7]},
"convective_mixing_m2_s":      {"values": [0.1]}
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `coriolis_parameter_s_inv` | number | 1/s | 0 | \|f\| ≤ 2Ω = 1.4584×10⁻⁴ | no | f = 2Ω sin(latitude) on an f-plane, applied in both the internal and the external mode (solver option `coriolis`; Hydrodynamics Ch 11). |
| `horizontal_viscosity_m2_s` | number | m²/s | 0 | ≥ 0 | no | Constant horizontal eddy viscosity of momentum (`horizontalViscosity`; Hydrodynamics Ch 8). |
| `neutral_viscosity_m2_s` | number | m²/s | 10⁻² | ≥ 0 | no | Neutral eddy viscosity ν₀ of the Richardson closure (`neutralViscosity`; Hydrodynamics Table 7-1). |
| `background_viscosity_m2_s` | number | m²/s | 10⁻⁶ | ≥ 0 | no | Background viscosity ν_b (`backgroundViscosity`). |
| `background_diffusivity_m2_s` | number | m²/s | 10⁻⁷ | ≥ 0 | no | Background diffusivity K_b (`backgroundDiffusivity`). |
| `convective_mixing_m2_s` | number | m²/s | 0.1 | ≥ 0 | no | Convective mixing K_c across a statically unstable interface (`convectiveMixing`). |

Remarks:
- f is the parameter, not the latitude: at 40° N, f = 9.37×10⁻⁵ 1/s. The bound refuses a latitude
  given in degrees.
- The four Richardson coefficients set the default vertical-mixing closure (Hydrodynamics Ch 7).
- The `args-hydrodynamics` case runs with all six.

Messages (initialization): `<argument> requires one finite value`;
`coriolis_parameter_s_inv must not exceed 2 Omega = 1.4584e-4 1/s in magnitude (f = 2 Omega sin(latitude), not the latitude)`;
`<argument> must be nonnegative`.

### 2.2.26 Arguments: `salinity_species` and `vertical_mixing_closure` {#fvq_engine_arg_salinity_closure}

Purpose:
Name the species whose concentration is salinity in the equation of state, and choose the
vertical-mixing closure.

Format:
```json
"conservative_species":    {"salt": 0.5},
"salinity_species":        "salt",
"vertical_mixing_closure": "k-epsilon"
```

Parameters:

| Name | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `salinity_species` | text | | none (fresh water) | a transported species in `kg/m3` | no | The species read as salinity S in kg/m³ (about PSU) by the equation of state (solver option `salinitySpeciesId`; Hydrodynamics Ch 6). Not temperature, age or a benthic store. |
| `vertical_mixing_closure` | text | | `richardson` | `richardson`, `k-epsilon` | no | `richardson` is the Richardson-number closure set by the coefficients of 2.2.25; `k-epsilon` is the two-equation closure with its standard coefficients (`useTurbulenceClosure`; Hydrodynamics Ch 7). |

Remarks:
- A conservative species is in kg/m3, so it can carry salinity; a deck species must be declared in
  `kg/m3`.
- With `k-epsilon`, the four Richardson coefficients of 2.2.25 have no effect and are refused.
- The C API reaches neither option.
- The `args-salinity-closure` case runs with both.

Messages (initialization): `salinity_species '<id>' is not a registered species`;
`salinity_species '<id>' must be a transported species in kg/m3 (salinity in kg/m3, about PSU)`;
`vertical_mixing_closure must be richardson or k-epsilon, not '<text>'`;
`<argument> sets the Richardson closure, which vertical_mixing_closure k-epsilon replaces`.

## 2.3 Mesh and Vertical Grid Inputs {#fvq_engine_ch2_meshes}

A FVQual domain is a horizontal mesh of faces, each extruded into a column of sigma layers. The
horizontal mesh reaches the component in one of three ways:

1. A **mesh package**, written by `fvqual import-mesh` from SWMM-2D or SMS 2DM text: a JSON manifest
   that carries the datum, source identities, roughness, initial depths and boundary rows, plus a
   UGRID NetCDF companion that carries the geometry. This is the route for a surveyed reservoir.
2. A **raw UGRID NetCDF file** from another mesh generator. It supplies topology and node
   coordinates, and node elevations when the file declares them, but no datum, roughness, depth or
   boundary rows.
3. **No mesh**: the generated rectangular basin described by `geometry_counts` and `geometry_values`
   (@ref fvq_engine_ch2_arguments).

The composition names the package or the raw file in the `mesh` argument (see
@ref fvq_engine_ch2_arguments). The vertical grid comes from `layer_count` or `sigma_interfaces` and
is described in @ref fvq_engine_ch2_mesh_sigma. The command-line tools that prepare and check a mesh
before a run are `fvqual import-mesh`, `fvqual inspect-mesh` and `fvqual mesh`; Chapter 3 lists their
exit codes (@ref fvq_engine_ch3_cli).

| Step | Tool | Reads | Writes |
|---|---|---|---|
| Convert survey text | `fvqual import-mesh` | `.2dm` text (SWMM-2D or SMS) | `<name>.mesh.json` and `<name>.mesh.nc` |
| Qualify the geometry | `fvqual inspect-mesh` | `<name>.mesh.json` | Report on standard output, and optionally a new JSON file |
| Screen a sigma grid | `fvqual mesh` | `<name>.mesh.json` or a UGRID `.nc` | Summary on standard output |
| Run | `fvqual run` | Composition with `"mesh": {"@uri": "<name>.mesh.json"}` | Results (Chapter 3) |

All three mesh commands are implemented in [apps/fvqual/main.cpp](../../../../apps/fvqual/main.cpp)
and [apps/fvqual/meshimport.cpp](../../../../apps/fvqual/meshimport.cpp). The text grammars, the
package writer and reader, and the UGRID reader are HydroCoupleSDK code
([meshpackage.cpp](https://github.com/HydroCouple/HydroCoupleSDK/blob/fd1ad071cb9c5b08e81b25291417c947204697ec/src/hydrocouplesdk/io/meshpackage.cpp),
[ugridreader.cpp](https://github.com/HydroCouple/HydroCoupleSDK/blob/fd1ad071cb9c5b08e81b25291417c947204697ec/src/hydrocouplesdk/io/ugridreader.cpp),
inspected at revision `fd1ad07`); FVQual then applies its own topology and geometry checks
([src/mesh/horizontalmesh.cpp](../../../../src/mesh/horizontalmesh.cpp)).

### 2.3.1 Mesh source files: SWMM-2D and SMS 2DM {#fvq_meshtext}

`fvqual import-mesh` reads two text grammars and decides which one a file uses from its first data
line: a line whose first token starts with `[` selects SWMM-2D sections, and a first card of `MESH2D`,
`ND`, `E3T` or `E4Q` selects SMS 2DM. One file may not mix the two.

#### Record: lexical rules shared by both grammars {#fvq_engine_ch2_mesh_lexical}

Purpose:
Defines how the importer splits a line into tokens before it interprets any section or card.

Format:
```text
token token "quoted token" token   ; comment
;; KEY: value
```

Remarks:
- Tokens are separated by spaces or tabs. A pair of double quotes groups a token that contains
  spaces; the quotes are removed. An unterminated quote is an error.
- A semicolon outside quotes ends the line. Blank lines and comment-only lines are skipped.
- A line whose first non-blank characters are `;;` and that contains a colon is a **metadata
  header**. The text between `;;` and the colon, trimmed and converted to upper case, is the key; the
  text after the colon, trimmed, is the value. Only the keys `UNITS` and `SOURCE_CRS` are used; other
  `;;` lines are comments. A key that appears twice with different values is an error.
- `UNITS` must name the units of both the XY and Z numbers in the file, and must agree with
  `--xy-units` and `--z-units`: `SI (m)`, `m`, `metre`, `meter`, `metres` and `meters` mean 1 m;
  `ft` and `feet` mean 0.3048 m; `us-survey-ft` and `US survey foot` mean 1200/3937 m. Any other
  value is refused.
- `SOURCE_CRS` must equal the `--crs` option text. With a GDAL-enabled SDK the two are also accepted
  when GDAL reports them as the same reference system.
- Numbers must be complete, finite decimal tokens (`1e-3` is accepted, `12m` is not). Integer fields
  (node and face indices) must be complete integers.
- Section names and card names are case sensitive and must be written as shown.

Messages:
`unterminated quoted token`; `conflicting source metadata headers`;
`unrecognized source UNITS header: <value>`;
`source UNITS header disagrees with explicit XY/Z units`;
`source CRS header disagrees with explicit CRS`; `expected integer, got '<token>'`;
`expected finite number, got '<token>'`. Every grammar message is printed as
`error: surface mesh line <n>: <message>`. Errors found after the whole file is read (an unknown
node ID, a negative roughness or depth, a boundary row out of range) report the number of the
**last** line of the file, not of the offending row.

#### Record: SWMM-2D sections {#fvq_engine_ch2_mesh_swmm}

Purpose:
The section format of the OpenSWMM 2D surface mesh. It carries vertex coordinates and elevations,
triangles and quadrilaterals with Manning roughness, optional initial depths and region tags, and
native boundary rows.

Format:
```text
[2D_VERTICES]
x y z
[2D_TRIANGLES]
n0 n1 n2 roughness [depth] [tag]
[2D_QUADS]
n0 n1 n2 n3 roughness [depth] [tag]
[2D_BOUNDARY_CONDITIONS]
face local_edge type [param1] [param2] [group]
[ANY_OTHER_SECTION]
token token ...
```

Parameters:

| Section | Field | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|---|
| `[2D_VERTICES]` | `x`, `y` | number | `--xy-units` | none | finite | yes | Plan coordinates. The vertex index is its zero-based row position in the section. |
| `[2D_VERTICES]` | `z` | number | `--z-units` | none | finite | yes | Elevation, positive up, in the declared vertical datum. |
| `[2D_TRIANGLES]` | `n0 n1 n2` | integer | index | none | existing vertex rows | yes | Vertices around the face perimeter, each once. |
| `[2D_QUADS]` | `n0 n1 n2 n3` | integer | index | none | existing vertex rows | yes | Vertices around a strictly convex quadrilateral. The quad stays one face. |
| both cell sections | `roughness` | number | s/m^(1/3) | none | ≥ 0 | yes | Manning n of the face. |
| both cell sections | `depth` | number | `--depth-units` | 0 | ≥ 0 | no | Initial water depth of the face. |
| both cell sections | `tag` | text | none | empty | any token | no | Region tag kept in `region_tags`. |
| `[2D_BOUNDARY_CONDITIONS]` | `face` | integer | index | none | 0 to faces − 1 | yes | Package face index (see face order below). |
| `[2D_BOUNDARY_CONDITIONS]` | `local_edge` | integer | index | none | 0 to vertices − 1 of that face | yes | Edge of the face, numbered as described below. |
| `[2D_BOUNDARY_CONDITIONS]` | `type` | text | none | none | nonempty | yes | Native boundary type, kept as written (for example `INFLOW`, `WALL`). |
| `[2D_BOUNDARY_CONDITIONS]` | `param1`, `param2` | text | none | absent | any token | no | Kept as text in `parameters`. Use `*` as a placeholder. |
| `[2D_BOUNDARY_CONDITIONS]` | `group` | text | none | empty | any token except `*` | no | Group name; `*` means none. Tokens after the sixth are ignored. |

Remarks:
- **Face order.** Faces are numbered with all triangles first, in file order, then all quads, in file
  order, whatever order the two sections appear in. Face *f* of the package is column *f* of the
  model, and its `face_ids` entry is the decimal string of *f*.
- **Attribute tail.** After `roughness`, a token that starts with a digit, `+`, `-` or `.` is the
  depth; any other token is the tag. A depth may be followed by a tag. A tag followed by another
  token is refused as ambiguous. Tokens after the depth and tag are ignored.
- **Depths are all or nothing.** If any face states a depth, every face without one gets depth 0 and
  the package stores one depth per face; if no face states a depth, the package stores an empty
  depth list. A face with depth 0 has its initial surface on its bed, which the run refuses unless
  `initial_surface_elevation_m` sets the stage (@ref fvq_engine_ch2_mesh_sigma).
- **Local edge numbering.** For a face whose vertices are listed as positions 0 to *n* − 1 in the
  source row, local edge *e* joins the vertices at positions (*e* + 1) mod *n* and (*e* + 2) mod *n*.
  For the quad `0 1 2 3`, edge 3 joins vertices 0 and 1, edge 0 joins 1 and 2, edge 1 joins 2 and 3,
  and edge 2 joins 3 and 0. The edge must lie on the exterior of the mesh.
- **Other sections.** Rows of every other bracketed section (infiltration, coupling, options, and the
  boundary rows themselves) are kept verbatim, as arrays of tokens, in the manifest's
  `source_sections`. FVQual does not act on them: native infiltration and coupling rows describe
  SWMM's ownership of those processes, and keeping them is provenance, not a request to model them.
- Write each vertex once; the closing edge back to the first vertex is implied. Two vertices at the
  same coordinates with different indices are refused when both are used (see
  @ref fvq_engine_ch2_mesh_checks).

Example:
The pond of the `mesh-swmm2d` example, surveyed in feet. The triangles carry depths and a quoted tag;
the quad carries a tag and no depth, so its package depth is 0. The two boundary rows name the west
edge of the quad (face 2, local edge 2: vertices 3 and 0) and the south edge of the first triangle
(face 0, local edge 2: vertices 1 and 4).

@verbinclude mesh-swmm2d/pond.2dm

Messages:
`node needs x y z`; `cell needs vertex IDs and SWMM roughness`; `ambiguous cell attribute tail`;
`negative roughness or depth`; `cell references unknown node id`; `duplicate node id`;
`boundary needs cell, edge and type`; `boundary cell out of range`;
`boundary local edge out of range`; `mixed SMS and SWMM grammars`;
`unrecognized mesh grammar/card '<token>'` (a data row before any section header).

#### Record: SMS 2DM cards {#fvq_engine_ch2_mesh_sms}

Purpose:
The card format written by SMS and many mesh generators. It carries explicit node and element IDs and
an optional material number, and no roughness or initial depth.

Format:
```text
MESH2D
ND  id x y z
E3T id n0 n1 n2 [material]
E4Q id n0 n1 n2 n3 [material]
```

Parameters:

| Card | Field | Type | Units | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `MESH2D` | none | none | none | none | no | Ignored header card. |
| `ND` | `id` | integer | none | unique | yes | Source node ID. Package node indices follow `ND` card order. |
| `ND` | `x y z` | number | `--xy-units`, `--z-units` | finite | yes | Coordinates and elevation, positive up. |
| `E3T`, `E4Q` | `id` | text | none | unique, nonempty | yes | Source element ID, kept as written in `face_ids`. |
| `E3T`, `E4Q` | `n0 …` | integer | node ID | existing `ND` IDs | yes | Three or four node IDs around the perimeter. |
| `E3T`, `E4Q` | `material` | text | none | any token | no | Kept as the region tag. It supplies neither roughness nor depth. Later tokens are ignored. |

Remarks:
- Every card other than `MESH2D`, `ND`, `E3T` and `E4Q` (for example `NS`, `E2L`, `MAT`,
  `NUM_MATERIALS_PER_ELEM`) is refused with
  `unsupported SMS card '<card>'; export geometry plus explicit metadata`. Export geometry only.
- Node IDs are read as integers, so the ID `010` is stored as `"10"`. Element IDs are stored as the
  token text.
- Faces are ordered triangles first, then quads, each in card order, as in SWMM-2D. The package
  roughness and depth lists are empty: the run uses the default Manning coefficient (0.03) and the
  stage from `initial_surface_elevation_m`.
- There is no SMS boundary card; assign open boundaries in the composition by node indices
  (@ref fvq_engine_ch2_mesh_boundaries).

Example:
The SMS form of the three-face basin. Its node record order equals the SWMM vertex order, so the edge
between source nodes 10 and 20 is the package pair `[0, 1]`, and the package `face_ids` are
`["810", "820", "700"]` with `region_tags` `["9", "9", "8"]`.

@verbinclude three-face/basin-sms.2dm

Messages:
`node needs x y z`; `duplicate node id`; `cell needs vertex IDs and SWMM roughness` (too few node
IDs); `cell references unknown node id`; `mixed SMS and SWMM grammars`;
`unsupported SMS card '<card>'; export geometry plus explicit metadata` (another card in an SMS
file); `unrecognized mesh grammar/card '<card>'` (a card before the grammar is known).

### 2.3.2 Command: `fvqual import-mesh` {#fvq_engine_ch2_import_mesh}

Purpose:
Converts SWMM-2D or SMS 2DM text into a mesh package, after checking units, references and topology.

Format:
```sh
fvqual import-mesh <input.2dm> <output.mesh.json> --crs <CRS or LOCAL> --datum <name> \
    --elevation-kind <bed-elevation or terrain-elevation> \
    [--xy-units <unit>] [--z-units <unit>] [--depth-units <unit>]
```

Parameters:

| Flag | Type | Default | Valid values | Required | Meaning |
|---|---|---|---|---|---|
| `<input.2dm>` | path | none | readable file | yes | SWMM-2D or SMS 2DM text. |
| `<output.mesh.json>` | path | none | must not exist | yes | Manifest to write. The companion is the same path with the extension replaced by `.nc`. |
| `--crs` | text | none | `LOCAL`, or a projected CRS GDAL understands (`EPSG:32615`, WKT) | yes | Horizontal reference of the source coordinates. `LOCAL` declares a local Cartesian frame in meters. |
| `--datum` | text | none | nonempty, not `unknown` | yes | Name of the vertical datum of every elevation in the file and of all later stages and port elevations. Stored as given. |
| `--elevation-kind` | text | none | `bed-elevation`, `terrain-elevation` | yes | What `z` measures. FVQual runs only `bed-elevation` packages. |
| `--xy-units` | text | `m` | `m`, `ft` (0.3048 m), `us-survey-ft` (1200/3937 m) | no | Units of `x` and `y` in the file. |
| `--z-units` | text | `m` | same | no | Units of `z`. |
| `--depth-units` | text | `m` | same | no | Units of SWMM-2D initial depths. |

Remarks:
- Flags follow the two paths and are read in pairs; each needs a value. Their order is free.
- The importer converts coordinates, elevations and depths to meters. It does not move elevations
  between vertical datums and does not infer one.
- A CRS other than `LOCAL` needs an SDK built with GDAL. GDAL must report it as projected; the
  importer rewrites it with meter units (adjusting false easting and northing) before it is stored,
  because the package coordinates are in meters. Reproject geographic longitude and latitude first.
- After reading, the package is validated (@ref fvq_engine_ch2_mesh_checks) and FVQual builds its
  horizontal mesh; a failure there writes nothing.
- The command refuses to overwrite: if the manifest or its `.nc` companion exists, choose a new name.
  If writing fails part way, both outputs are removed.
- On success it prints the manifest path, the triangle, quad and boundary-row counts and the datum.

Example:
From the three-face case (@ref fvq_meshcase):

```text
fvqual import-mesh basin.2dm basin.mesh.json --crs LOCAL --datum synthetic-bed --elevation-kind bed-elevation
exit 0
saved basin.mesh.json
triangles 2
quads 1
boundaries 1
coordinate units m; elevation positive up in synthetic-bed
```

Messages:
`usage: fvqual import-mesh …` (fewer than two paths); `mesh import option needs a value`;
`unknown mesh import option: <flag>`;
`declare horizontal CRS, vertical datum and elevation kind (bed-elevation or terrain-elevation)`;
`unsupported length unit '<unit>'; use m, ft or us-survey-ft`;
`projected CRS validation requires a GDAL-enabled SDK; use LOCAL only for an explicitly local Cartesian domain`;
`declare a valid projected source CRS`; `mesh CRS must be projected; reproject geographic coordinates before import`;
`cannot open surface mesh: <path>`; `mesh package outputs already exist; choose a new destination`;
`mesh packages require an SDK built with NetCDF`; the grammar messages of
@ref fvq_engine_ch2_mesh_lexical, @ref fvq_engine_ch2_mesh_swmm and @ref fvq_engine_ch2_mesh_sms; and
the validation and geometry messages of @ref fvq_engine_ch2_mesh_checks. All are printed as
`error: <message>` with exit status 1.

### 2.3.3 Mesh package files {#fvq_meshpackage}

A mesh package is two files that must stay together: the manifest `<name>.mesh.json` and its UGRID
companion `<name>.mesh.nc`. The manifest names the companion by a path relative to itself, and a
fingerprint ties the two: editing or replacing either one alone makes the package unreadable.
Regenerate the pair after any geometry change.

#### File: package manifest (`*.mesh.json`) {#fvq_engine_ch2_mesh_manifest}

Purpose:
Records what the geometry means: references, units, source identities, per-face attributes and the
native boundary rows.

Parameters:

| Key | Type | Value written by the importer | Read and checked |
|---|---|---|---|
| `schema` | string | `hydrocouple-mesh-package` | Must equal that value. |
| `version` | string | `1.0` | Must equal that value. |
| `mesh` | string | Companion file name | Path relative to the manifest's folder. |
| `mesh_name` | string | `mesh2d` | Topology variable read from the companion. |
| `geometry_fingerprint` | string | `fnv1a64:` and 16 hexadecimal digits | Must match the geometry read from the companion (node x, y, z, face offsets and nodes, edges, mesh name). It is a content identity, not a security signature. |
| `horizontal_crs` | string | `LOCAL` or meter-unit WKT | Required; same rules as `--crs`. |
| `vertical_datum` | string | `--datum` | Required, not `unknown`. |
| `elevation_kind` | string | `bed-elevation` or `terrain-elevation` | Required. FVQual refuses a terrain package. |
| `horizontal_units`, `vertical_units` | string | `m`, `m` | Must be `m`. |
| `positive` | string | `up` | Must be `up`. |
| `node_ids` | string array | One per node | One per node, nonempty and unique. |
| `face_ids` | string array | One per face | One per face, nonempty and unique. |
| `region_tags` | string array | One per face, possibly empty strings | One per face. |
| `roughness` | number array | Manning n per face (SWMM-2D), or empty (SMS) | Empty or one finite value ≥ 0 per face. Applied to the run when present. |
| `initial_depth_m` | number array | Depth per face in meters, or empty | Empty or one finite value ≥ 0 per face. |
| `boundaries` | array of objects | One per native boundary row | Each object has `nodes` (two package node indices), `type` (nonempty), `group` and `parameters` (strings). Each pair must be one exterior edge, used once. |
| `source_sections` | object | Native section name to array of token arrays | Must be an object; not interpreted. |
| `provenance` | object | `source`, `source_fingerprint`, `format` (`SWMM-2D` or `SMS-2DM`), `source_horizontal_units`, `source_vertical_units`, `source_depth_units`, `source_horizontal_crs`, `source_headers`, `quad_conversion` (`none`) | Must be an object; not interpreted. |

Remarks:
- Every key above is required when the package is read, including the empty arrays.
- Indices in `boundaries` and in the composition's `node_pairs` are zero-based **package** node
  indices, not source IDs. Use `node_ids` to translate an SMS node ID.
- `face_ids` order is column order. Per-face composition inputs (initial stage, per-column weather)
  follow it.

Example:
The manifest the `mesh-swmm2d` example writes. Coordinates are converted from feet, and the tag-only
quad has depth 0:

```text
"initial_depth_m": [6.096, 6.7056000000000004, 0.0],
"region_tags": ["east bay", "east bay", "inlet"],
"roughness": [0.03, 0.03, 0.025],
"boundaries": [
  {"group": "west", "nodes": [3, 0], "parameters": ["0.5", "*"], "type": "INFLOW"},
  {"group": "", "nodes": [1, 4], "parameters": [], "type": "WALL"}
],
"source_sections": {
  "[2D_BOUNDARY_CONDITIONS]": [["2", "2", "INFLOW", "0.5", "*", "west"], ["0", "2", "WALL"]],
  "[2D_INFILTRATION]": [["2", "CONSTANT", "0.1"]]
}
```

Messages (printed as `mesh package: <message>` when the manifest is read):
`cannot open mesh package manifest`; `unsupported mesh package schema/version`;
`package coordinates must be metres, positive up`;
`mesh geometry fingerprint disagrees with manifest`; `boundary needs two endpoint indexes`;
a missing key reports the JSON library's `key '<name>' not found` text; and the validation messages
of @ref fvq_engine_ch2_mesh_checks.

#### File: UGRID companion (`*.mesh.nc`) {#fvq_engine_ch2_mesh_ugrid}

Purpose:
Holds the horizontal geometry as a CF-1.11 / UGRID-1.0 NetCDF-4 file that other UGRID tools can read.

Parameters (as written by the importer, for a mesh named `mesh2d`):

| Item | Shape | Contents |
|---|---|---|
| `mesh2d` | scalar int | Topology variable: `cf_role = "mesh_topology"`, `topology_dimension = 2`, `node_coordinates = "mesh2d_node_x mesh2d_node_y mesh2d_node_z"`, `face_node_connectivity = "mesh2d_face_nodes"`. |
| `mesh2d_node_x`, `mesh2d_node_y` | `mesh2d_nNodes` | Coordinates in meters, package node order. |
| `mesh2d_node_z` | `mesh2d_nNodes` | Elevation in meters, positive up. |
| `mesh2d_face_nodes` | `mesh2d_nFaces` × `mesh2d_maxFaceNodes`, int64 | Node indices around each face, `start_index = 0`, unused trailing slots `_FillValue = -1`. |
| `time` | unlimited, zero records | Present but empty. The companion holds geometry only. |

Remarks:
- The connectivity rows are the faces in package order. A triangle in a mesh that also has quads
  carries one fill entry.
- In memory FVQual stores the same connectivity without padding: `faceNodes` lists every face's
  nodes in turn and `faceNodeOffsets[f]` to `faceNodeOffsets[f+1]` delimits face *f*. For the
  three-face case, `faceNodes = [1,4,2, 4,5,2, 0,1,2,3]` and `faceNodeOffsets = [0,3,6,10]`.

Example:
`ncdump -h` of the three-face companion:

```text
dimensions:
	time = UNLIMITED ; // (0 currently)
	mesh2d_nNodes = 6 ;
	mesh2d_nFaces = 3 ;
	mesh2d_maxFaceNodes = 4 ;
variables:
	int mesh2d ;
		mesh2d:cf_role = "mesh_topology" ;
		mesh2d:topology_dimension = 2 ;
		mesh2d:node_coordinates = "mesh2d_node_x mesh2d_node_y mesh2d_node_z" ;
		mesh2d:face_node_connectivity = "mesh2d_face_nodes" ;
	double mesh2d_node_x(mesh2d_nNodes) ;
	double mesh2d_node_y(mesh2d_nNodes) ;
	double mesh2d_node_z(mesh2d_nNodes) ;
	int64 mesh2d_face_nodes(mesh2d_nFaces, mesh2d_maxFaceNodes) ;
		mesh2d_face_nodes:start_index = 0 ;
		mesh2d_face_nodes:_FillValue = -1LL ;
```

and its connectivity, `ncdump -v mesh2d_face_nodes`:

```text
 mesh2d_face_nodes =
  1, 4, 2, _,
  4, 5, 2, _,
  0, 1, 2, 3 ;
```

#### File: raw UGRID NetCDF from other producers {#fvq_engine_ch2_mesh_raw_ugrid}

Purpose:
Lets a mesh made by another UGRID tool (Delft3D-FM grid editor, xugrid, QGIS plug-ins) be used
without a package, or inspected with `fvqual mesh`.

Remarks — what the reader requires and how it interprets the file:
- The topology variable is the first variable with `cf_role = "mesh_topology"`, or the one named by
  `--mesh-name` in `fvqual mesh`. The composition's `mesh` argument always takes the first.
- `node_coordinates` must name at least two one-dimensional coordinate variables of equal length;
  their values are read as doubles in the order x, y.
- Node elevations come from the variable named in the topology's `node_z` attribute, else its
  `node_elevation` attribute, else a third name in `node_coordinates`. A declared elevation variable
  must exist and have one value per node. With none, the mesh has no elevations: `fvqual mesh`
  refuses it, and a run places every bed at the uniform `-depth` of `geometry_values`.
- `face_node_connectivity` names a two-dimensional integer variable. Its `start_index` attribute may
  be 0 or 1 (default 0); its `_FillValue` (default −1) marks padding, which must come after all real
  entries in a row. If the topology names a `face_dimension` that is the second dimension, the array
  is transposed. `edge_node_connectivity`, when present, is read the same way.
- A raw file supplies no datum, roughness, depth, identities or boundary rows. Initial stage then
  defaults to 0 m (or `initial_surface_elevation_m`), roughness to 0.03, and no imported boundary
  needs mapping. The output reference is left empty.

Messages:
`The file could not be opened as NetCDF: <path>`; `The file holds no UGRID mesh topology variable.`;
`The file holds no mesh named <name>.`; `The mesh does not name both node coordinate variables.`;
`The file names a coordinate variable it does not hold: <name>`;
`<name> is not a one-dimensional coordinate variable.`;
`The mesh's x and y coordinates are of different lengths.`;
`Declared node elevations do not match coordinate count.`;
`<name> start_index must be zero or one.`;
`Invalid or non-trailing connectivity padding in face <f>`; `The mesh holds no nodes.`;
`<name> is not a two-dimensional connectivity variable.`;
`<name> does not contain declared entity dimension <dimension>`.

#### What FVQual checks when it builds a horizontal mesh {#fvq_engine_ch2_mesh_checks}

Package validation (SDK, at import and every read) refuses: a missing or `unknown` reference; a mesh
without faces or without one elevation per node; identity or tag arrays of the wrong length; empty or
duplicate IDs; nonfinite coordinates or elevations; negative or nonfinite roughness or depth; a face
with fewer than three nodes or a repeated node; an edge shared by more than two faces; a boundary pair
that is not one unused exterior edge. FVQual's horizontal mesh build
(`HorizontalMesh::build`, [src/mesh/horizontalmesh.cpp](../../../../src/mesh/horizontalmesh.cpp))
then requires:

| Check | Rule | Message |
|---|---|---|
| Faces present | At least one face | `horizontal mesh has no faces` |
| Face size | At least three nodes | `face <f> has fewer than 3 nodes` |
| Repeated node | A node appears once per face | `face <f> repeats a node` |
| Zero-length edge | Consecutive nodes have different coordinates | `face <f> has a zero-length edge` |
| Simple polygon | Nonadjacent sides of a face do not touch or cross | `face <f> is not a simple polygon` |
| Convex quad | A four-node face turns the same way at every corner | `face <f> is not a strictly convex quadrilateral` |
| Area | Shoelace area is positive after winding is normalized to counterclockwise | `face <f> is degenerate (zero or ill-defined area)` |
| Manifold edges | An edge belongs to one or two faces | `edge (<a>, <b>) is shared by more than two faces (non-manifold mesh)` |
| Consistent orientation | Two faces traverse a shared edge in opposite directions | `adjacent faces overlap or traverse a shared edge in the same direction` |
| Normal distance | Each centroid lies on its own side of every edge | `edge <e> has a nonpositive centroid-to-face normal distance` |
| Coincident nodes | No two used nodes share x and y | `distinct used nodes <a> and <b> have duplicate coordinates; merge and remap explicitly` |
| Overlap | No two faces cross, contain each other's vertices, or meet at a T-junction | `faces <f> and <g> overlap (crossing edges)`, `… overlap (contained vertex)`, `… have a T-junction or partially overlapping edges` |
| Boundary manifold | Each boundary node touches exactly two boundary edges | `boundary branches at node <n> (non-manifold vertex)` |
| Finite values | Coordinates and elevations are finite | `horizontal mesh has non-finite coordinates or elevations` |

Faces with more than four nodes are accepted from raw UGRID (they need only be simple polygons). Each
face's bed elevation is the mean of its node elevations. Edges are numbered in the order faces first
claim them; the first face to claim an edge is its left face and the edge normal points out of it.

### 2.3.4 Command: `fvqual inspect-mesh` and the qualification report {#fvq_engine_ch2_inspect_mesh}

Purpose:
Reads a package, rebuilds its horizontal mesh, checks every declared boundary row against the
exterior edges, and reports the topology and grid-quality numbers a reviewer needs before the package
is used.

Format:
```sh
fvqual inspect-mesh <package.mesh.json> [--report <new-report.json>]
```

Remarks:
- The report is always printed on standard output. With `--report` it is also written to a file
  that must not exist yet. `--report` is the only option.
- `geometry_valid` is `true` in every report that is printed; a failed check prints an error
  instead and exits 1. `reservoir_ready` is always `false`: the inspection says nothing about the
  bathymetry's datum, wet columns or solver behavior.

Parameters (report fields, schema `fvqual-mesh-qualification`, version `1.0`):

| Field | Units | Meaning |
|---|---|---|
| `package` | path | Absolute path of the manifest inspected. |
| `nodes`, `faces`, `edges` | count | Mesh sizes. |
| `triangles`, `quads`, `polygons` | count | Faces with 3, 4 and more than 4 nodes. |
| `boundary_edges` | count | Edges with one face. |
| `boundary_loops` | count | Connected chains of boundary edges: one outer outline plus one per island or hole. |
| `connected_domains` | count | Face groups connected through shared edges. More than one means separate water bodies. |
| `mapped_boundaries` | count | Boundary rows in the package. |
| `area_m2`, `minimum_area_m2`, `maximum_area_m2` | m² | Total, smallest and largest face area. |
| `minimum_normal_distance_m` | m | Smallest projection, on an edge normal, of the centroid-to-centroid vector (or centroid-to-midpoint at the boundary). Small values limit the time step and the accuracy of gradients. |
| `maximum_nonorthogonality_degrees` | degrees | Largest angle between an edge normal and the line joining the centroids on either side. |
| `maximum_relative_closure_error` | none | Largest \f$ \vert \sum_e L_e \mathbf{n}_e \vert / \sum_e L_e \f$ over faces; round-off for a valid mesh. |
| `horizontal_crs`, `vertical_datum`, `elevation_kind` | text | Copied from the manifest. |
| `coordinate_units`, `quad_conversion` | text | Always `m` and `none`. |
| `provenance` | object | Copied from the manifest. |
| `geometry_valid`, `reservoir_ready` | boolean | Always `true` and `false` (see Remarks). |
| `qualification_note` | text | Fixed reminder of what the inspection does not establish. |

Example:
From the three-face case; the `package` path is that of the working copy:

```text
fvqual inspect-mesh basin.mesh.json --report geometry.json
exit 0
{
  "area_m2": 200.0,
  "boundary_edges": 6,
  "boundary_loops": 1,
  "connected_domains": 1,
  "coordinate_units": "m",
  "edges": 8,
  "elevation_kind": "bed-elevation",
  "faces": 3,
  "geometry_valid": true,
  "horizontal_crs": "LOCAL",
  "mapped_boundaries": 1,
  "maximum_area_m2": 100.0,
  "maximum_nonorthogonality_degrees": 26.565051177078008,
  "maximum_relative_closure_error": 1.5141092068324893e-17,
  "minimum_area_m2": 50.0,
  "minimum_normal_distance_m": 3.333333333333332,
  "nodes": 6,
  "package": ".../three-face/basin.mesh.json",
  "polygons": 0,
  "provenance": {
    "format": "SWMM-2D",
    "quad_conversion": "none",
    "source": "basin.2dm",
    "source_depth_units": "m",
    "source_fingerprint": "fnv1a64:38091a4afec1d108",
    "source_headers": {
      "SOURCE_CRS": "LOCAL",
      "UNITS": "SI (m)"
    },
    "source_horizontal_crs": "LOCAL",
    "source_horizontal_units": "m",
    "source_vertical_units": "m"
  },
  "quad_conversion": "none",
  "quads": 1,
  "qualification_note": "Geometry inspection does not establish bathymetry, wet columns or solver convergence. Boundary loops require comparison with the intended outline; holes are not automatically gaps.",
  "reservoir_ready": false,
  "schema": "fvqual-mesh-qualification",
  "triangles": 2,
  "version": "1.0",
  "vertical_datum": "synthetic-bed"
}
```

Messages:
`usage: fvqual inspect-mesh <package.mesh.json> [--report <report.json>]`;
`inspect-mesh accepts only --report <new report.json>`;
`declared boundary endpoints must identify an exterior mesh edge`;
`report exists; choose a new path`; `cannot write mesh report`; and the package and geometry
messages above, each as `error: <message>`.

| Report result | What to examine in the input |
|---|---|
| Unknown node ID, repeated vertex | SMS: the explicit node IDs. SWMM-2D: vertex rows count from zero. Do not repeat the first vertex at the end. |
| T-junction, crossing edges, nonconvex quad | Put matching vertices on both sides of each shared edge; reorder face vertices around the perimeter or remesh the patch. |
| Boundary pair rejected | Translate source IDs through `node_ids`; check that the two nodes are consecutive on one exterior face and that no other row claims the edge. |
| Fingerprint disagrees | The manifest and companion come from different imports, or one was edited. Re-import. |
| More `connected_domains` or `boundary_loops` than intended | A gap or a missing face between parts that should connect. |

### 2.3.5 Boundary assignment {#fvq_engine_ch2_mesh_boundaries}

A package's boundary rows record what the source model said about its edges; they do not set FVQual
hydraulics. When a run loads a package, the component requires every boundary row whose `type` is not
exactly `WALL` to be matched by an `open_boundaries` operation (@ref fvq_engine_ch2_ob) whose
`node_pairs` contains the row's two node indices, in either order. Edges with no operation are walls.
Apart from that `WALL` test, the run does not read a row's `type`, `parameters` or `group`. The check is
`FVQualComponent::initializeArguments` in
[src/component/fvqualcomponent.cpp](../../../../src/component/fvqualcomponent.cpp).

Remarks:
- The match is on the pair only; the operation's own `type` (inflow, stage, transmissive or wall)
  decides the hydraulics. Mapping a native `OUTFLOW` row to an FVQual `wall` operation is allowed.
- A raw UGRID mesh has no boundary rows, so nothing needs mapping.
- Find a pair from the source row with the local edge rule (@ref fvq_engine_ch2_mesh_swmm), or read
  it from the manifest's `boundaries`.

Example:
The `mesh-unmapped` example imports one quad with an `OUTFLOW` row and a `WALL` row and runs without
any `open_boundaries` operation. The `WALL` row needs nothing; the `OUTFLOW` row stops the run:

@verbinclude mesh-unmapped/cell.2dm

```text
fvqual run case.json
exit 1
composition failed: Component "reservoir" failed to reach Initialized after initialize()
  - Argument initialization failed: imported boundary 'OUTFLOW' needs an explicit FVQual boundary mapping
```

The three-face case (@ref fvq_meshcase) shows the mapped form.

Messages:
`imported boundary '<type>' needs an explicit FVQual boundary mapping`;
`FVQual reservoir mesh requires declared bed elevations, not terrain`.

### 2.3.6 The sigma grid {#fvq_engine_ch2_mesh_sigma}

Each face becomes one column of `layer_count` cells. The vertical grid is a set of normalized
interfaces \f$ s_0 = 0 < s_1 < \dots < s_K = 1 \f$, measured from the free surface (0) to the bed (1),
that every column maps onto its own water depth. The configuration is a `SigmaSpec`
([src/mesh/sigmaspec.cpp](../../../../src/mesh/sigmaspec.cpp)); the per-column interfaces, thicknesses,
volumes and plan areas are computed by `LayeredMesh`
([src/mesh/layeredmesh.cpp](../../../../src/mesh/layeredmesh.cpp)) from the SDK's sigma generator.

#### Interface distributions

| Distribution | Selected by | Interfaces |
|---|---|---|
| Uniform | `layer_count` alone (run), or `fvqual mesh` without `--theta` or with `--theta 0` | \f$ s_k = k/K \f$ |
| Stretched | `fvqual mesh --theta θ` with θ > 0 | \f$ s_k = C(k/K) \f$ with \f$ C(s) = (1-b)\,\frac{\sinh(\theta s)}{\sinh\theta} + b\,\frac{\tanh(\theta(s-1/2)) + \tanh(\theta/2)}{2\tanh(\theta/2)} \f$ |
| Explicit | `sigma_interfaces` (run) | The supplied values. |

In the stretched form, θ (dimensionless, > 0) sets the clustering strength and *b* ∈ [0, 1] blends
surface clustering (*b* = 0) with clustering at both ends (*b* = 1). `fvqual mesh` always uses
*b* = 0, which concentrates layers near the surface where a thermocline forms. A run cannot select
the stretched form; give explicit `sigma_interfaces` instead.

Explicit interfaces must start at exactly 0, end at exactly 1 and increase strictly. The layer count
is the number of values less one; if `layer_count` is also supplied it must agree.

#### Mapping onto a column

For column *c* with free surface \f$ \eta_c \f$ (m) and bed \f$ b_c \f$ (m), the depth is
\f$ h_c = \eta_c - b_c \f$ and the nominal thickness of layer *k* (0 at the surface) is
\f$ \Delta z_k = (s_{k+1} - s_k)\, h_c \f$. The interfaces are accumulated downward from the
surface,

\f[ z_{c,0} = \eta_c, \qquad z_{c,k+1} = z_{c,k} - \Delta z_k, \qquad z_{c,K} = b_c , \f]

with the last interface pinned to the bed. A minimum layer thickness \f$ \delta \f$ (m) protects
shallow columns: if \f$ h_c < K\delta \f$ every layer gets \f$ h_c / K \f$; otherwise every layer
thinner than \f$ \delta \f$ is raised to \f$ \delta \f$ and the excess is taken from the thicker layers in
proportion to how far each exceeds \f$ \delta \f$, so the column depth is unchanged. A run uses
\f$ \delta = 0.05 \f$ m; `fvqual mesh` takes it from `--min-thickness`. The grid is regenerated every
step from the current surface, so cells move with the water.

A column's cell volume is its plan area times the layer thickness, or, when the column has a
hypsographic curve (W2 import, @ref fvq_engine_ch2_w2), the exact integral of the piecewise-linear
area curve between the two interfaces.

#### Bed, initial surface and wet columns

- **Bed.** A face's bed is the mean elevation of its nodes. A raw mesh without elevations, and the
  generated basin, use \f$ -d \f$ with *d* the depth in `geometry_values`.
- **Initial surface.** In order of precedence: `initial_surface_elevation_m` (one value, or one per
  face in face order); else bed plus the package `initial_depth_m`, when the package has depths;
  else 0 m.
- **Every column must start wet.** A column whose initial surface is at or below its bed stops the
  run with `initial water surface must lie above bed in every face`.
- **Elevation kind.** A package with `elevation_kind` `terrain-elevation` is refused: FVQual is a
  reservoir model and needs a surveyed bed in the declared datum.

#### Cell indexing

Cells are numbered face-major: `cell = face * layer_count + layer`, layer 0 at the surface. Every
layered output and every per-cell input (`initial_temperature_c`, `initial_velocity_x_m_s` with one
value per cell) uses this order (Chapter 3, @ref fvq_files).

Example:
In face 2 of the three-face case (bed −5 m, area 100 m²) the composition sets
`"sigma_interfaces": {"values": [0, 0.2, 0.6, 1]}` and a 0 m surface:

| Face 2 layer | Cell index | Top to bottom (m) | Thickness (m) | Initial volume (m³) |
|---|---|---|---|---|
| 0 | 6 | 0 to −1 | 1 | 100 |
| 1 | 7 | −1 to −3 | 2 | 200 |
| 2 | 8 | −3 to −5 | 2 | 200 |

Messages:
`layerCount must be at least 1`; `stretched layering requires theta > 0`;
`stretching blend b must lie in [0, 1]`; `minLayerThickness must be non-negative`;
`explicit layering needs at least 2 interfaces`; `sigma distribution needs at least 2 interfaces`;
`sigma distribution must span [0, 1] exactly`;
`sigma distribution must be strictly increasing (violated at interface <k>)`;
`layer_count disagrees with sigma_interfaces`;
`column <c> has a free surface at or below its bed (<surface> <= <bed>); every column must be wet (three-dimensional wetting and drying is not implemented)`
(`fvqual mesh`); `initial water surface must lie above bed in every face` (run).

#### Command: `fvqual mesh` {#fvq_engine_ch2_mesh_command}

Purpose:
Extrudes a mesh through a sigma grid at a uniform surface and screens it for the hydrostatic
inconsistency that makes sigma pressure gradients unreliable over steep bathymetry. Use it to choose a
layer count and to find slopes that need smoothing before a run.

Format:
```sh
fvqual mesh <mesh.nc or package.mesh.json> [--layers <n>] [--theta <θ>] [--surface <z>] \
    [--min-thickness <δ>] [--haney-limit <r>] [--mesh-name <name>]
```

Parameters:

| Flag | Type | Units | Default | Valid range | Meaning |
|---|---|---|---|---|---|
| path | path | none | none | `.json` package or UGRID file | A path ending in `.json` is read as a package (which must be `bed-elevation`); anything else as raw UGRID. |
| `--layers` | integer | count | 10 | ≥ 1 | Number of sigma layers. |
| `--theta` | number | none | 0 | ≥ 0 | Stretching intensity θ; 0 or less selects uniform layers. |
| `--surface` | number | m | 0 | above every bed | Uniform water-surface elevation. |
| `--min-thickness` | number | m | 0.05 | ≥ 0 | Minimum layer thickness δ. |
| `--haney-limit` | number | none | 0.2 | > 0 | Limit on the steepness ratio. |
| `--mesh-name` | text | none | first topology | existing variable | Topology variable in a raw UGRID file. Ignored for a package. |

Remarks:
- The screen is the steepness ratio of Haney (1991) for each interior edge between faces *L* and
  *R*, \f$ r = \vert h_L - h_R \vert / (h_L + h_R) \f$, with *h* the column depth at the given
  surface. The output reports the largest *r*, the number of interior edges above the limit, and the
  worst edge index. Where *r* exceeds the limit, the sigma-coordinate pressure gradient over that
  edge is prone to error; smooth the bathymetry there or refine the mesh.
- Exit status is 0 when no edge exceeds the limit and 1 when one does, so the command can gate a
  script. All other failures also exit 1. A value that is not a number (`--layers ten`) is refused
  with `error: --layers needs an integer, got 'ten'` (or `needs a number` for the real-valued
  options) before the mesh is read; the `msg-mesh-option` case runs it.
- `min centroid` is the shortest centroid-to-centroid distance across an interior edge. `water
  volume` integrates the extruded cells at the given surface.

Example:
The `mesh-haney` example extrudes a shelf that deepens from 1 m to 9 m across one edge. The face
depths are 5 m and 9 m, so \f$ r = 4/14 = 0.2857 \f$, which passes a 0.3 limit and fails the default:

@verbinclude mesh-haney/shelf.2dm

```text
fvqual mesh shelf.mesh.json --layers 5 --surface 0 --haney-limit 0.3
exit 0
mesh          mesh2d
nodes         6
faces         2
edges         7
layers        5
cells         10
plan area     200.000 m2
water volume  1400.000 m3
min centroid  10.000 m
Haney steepness max r = 0.285714 (limit 0.300000) — pass
fvqual mesh shelf.mesh.json --layers 5 --surface 0
exit 1
mesh          mesh2d
nodes         6
faces         2
edges         7
layers        5
cells         10
plan area     200.000 m2
water volume  1400.000 m3
min centroid  10.000 m
Haney steepness max r = 0.285714 (limit 0.200000) — 1 interior edge(s) exceed the limit, worst at edge 1; consider bathymetry smoothing or a hybrid z-sigma coordinate
```

The pond of `mesh-swmm2d`, extruded through four stretched layers (θ = 2) at a 0 m surface:

```text
fvqual mesh pond.mesh.json --layers 4 --theta 2 --surface 0 --min-thickness 0.2
exit 0
mesh          mesh2d
nodes         6
faces         3
edges         8
layers        4
cells         12
plan area     464.515 m2
water volume  3114.853 m3
min centroid  7.184 m
Haney steepness max r = 0.030303 (limit 0.200000) — pass
```

The volume checks by hand: the triangles (116.1288 m² each) have beds of −6.5024 m and −6.9088 m and
the quad (232.2576 m²) −6.7056 m, the means of their node elevations converted from feet.

Messages:
`'mesh' needs a NetCDF file path`; `<flag> needs a value`; `unknown option '<flag>'`;
`this build has NetCDF support disabled; reconfigure with -DFVQual_USE_NETCDF=ON`;
`reservoir sigma extrusion requires declared bed elevations`;
`the mesh carries no node elevations; FVQual needs bathymetry to build a sigma grid`; the raw UGRID,
package, geometry and sigma messages above.

### 2.3.7 Worked case: three faces from text files {#fvq_meshcase}

This case takes a six-vertex survey through import, qualification, boundary assignment and a water and
solute balance. It is the `three-face` example; its `COMMANDS` file runs every step below.

@verbinclude three-face/basin.2dm

The units header declares meters and the CRS header matches `--crs LOCAL`. Heights are positive up in
a local datum whose initial water surface is 0 m; every vertex is at −5 m, so every face bed is −5 m.
Face 0 is `[1,4,2]`, face 1 is `[4,5,2]` and face 2 is the quad `[0,1,2,3]`; their areas are 50, 50 and
100 m². The boundary row names face 2, local edge 3, whose vertices are positions 0 and 1 of the row:
nodes 0 and 1, the 10 m southern edge of the quad.

Import, qualify and screen the mesh:

```sh
fvqual import-mesh basin.2dm basin.mesh.json --crs LOCAL --datum synthetic-bed --elevation-kind bed-elevation
fvqual inspect-mesh basin.mesh.json --report geometry.json
fvqual mesh basin.mesh.nc --layers 3 --surface 0
```

The report gives 6 nodes, 3 faces, 8 edges, 6 boundary edges, 1 mapped boundary, 1 connected domain,
1 boundary loop and 200 m² (@ref fvq_engine_ch2_inspect_mesh). The raw-file screen gives:

```text
mesh          mesh2d
nodes         6
faces         3
edges         8
layers        3
cells         9
plan area     200.000 m2
water volume  1000.000 m3
min centroid  4.714 m
Haney steepness max r = 0.000000 (limit 0.200000) — pass
```

The composition loads the package, sets three nonuniform layers and a 0 m stage, and maps the imported
`INFLOW` row to an FVQual inflow on node pair `[0, 1]`:

@verbinclude three-face/case.json

The `mesh` URI is relative to the composition; the companion path inside the manifest is relative to
the manifest. The boundary inflow is a specific discharge, 0.001 m²/s inward per meter of edge,
carrying water at 18 °C and 0.002 kg/m³ of `tracer`. A source assigned to a column would instead take a
total discharge in m³/s (@ref fvq_engine_ch2_operations).

```text
fvqual run case.json
exit 0
completed 4 steps; manifest at ./output/run.json
```

Check the result independently. The basin starts with 1,000 m³. The edge is 10 m long, so it delivers
0.001 × 10 × 4 = 0.04 m³ in 4 s, carrying 0.04 × 0.002 = 0.00008 kg of tracer. At the last recorded
time (4 s), `output/fields.csv` holds:

| Item | Value | Expected |
|---|---|---|
| `water_volume` | 1000.0399999999994 | 1000.04 m³ |
| `budget_water_boundary_in` | 0.040000000000249059 | 0.04 m³ |
| `inventory_tracer` | 8.0000000000498157e-05 | 0.00008 kg |
| `budget_tracer_boundary_in` | 8.000000000049813e-05 | 0.00008 kg |
| `budget_water_residual` | −9.0949470177292824e-13 | 0 (round-off) |

A Python fragment that prints these from the working copy:

```python
import csv
from pathlib import Path

with Path("output/fields.csv").open() as stream:
    rows = list(csv.DictReader(stream))
last = max(float(row["time"]) for row in rows)
for row in rows:
    if float(row["time"]) == last and row["item"] in {
        "water_volume", "inventory_tracer", "budget_water_boundary_in"
    }:
        print(row["item"], row["value"])
```

The same geometry from SMS cards (@ref fvq_engine_ch2_mesh_sms) runs with `case-sms.json`, which
differs only in the mesh URI and output paths. Because the node record order was preserved, the edge
is still `[0, 1]`; because SMS carries no depth, the explicit 0 m stage sets the same 1,000 m³; and
because SMS carries no roughness, the default Manning coefficient 0.03 applies, which equals the
SWMM values here. The two runs record identical values for every item above.

## 2.4 Weather, Forcing and Open Boundaries {#fvq_engine_ch2_forcing}

Surface heat exchange, wind stress and open lateral boundaries are inputs of the component. Weather
comes from exactly one of three sources:

| Weather source | Input | Variables | Use it when |
|---|---|---|---|
| Operations section | `meteorology` (@ref fvq_engine_ch2_meteorology) | All eight weather variables, uniform or per column, piecewise constant in time, plus the exchange coefficients | The weather is known in advance and more than air temperature matters. |
| Time series argument | `met_air_temperature` (@ref fvq_engine_ch2_met_air) | Air temperature only, uniform, interpolated; the other variables keep their defaults | A standalone run driven by one air-temperature record. |
| Exchange input | `air_temperature` (@ref fvq_engine_arg_air_temperature "Section 2.2") | Air temperature per column from another component | A coupled run in which an atmospheric component provides the field. |

Without any of them the surface is adiabatic: no heat crosses it and no wind stress acts on it. The
`meteorology` section cannot be combined with either of the other two; the run stops with
`Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`
When `met_air_temperature` is given and an `air_temperature` input is also wired, the wired input
supplies the air temperature and the series only switches the heat exchange on.

Open boundaries (@ref fvq_engine_ch2_ob) open exterior mesh edges to inflow, a prescribed stage or free
outflow. Column sources, structures, outlet groups and transfers are in 2.5
(@ref fvq_engine_ch2_operations); recorded and coupled inflows in 2.7 (@ref fvq_engine_ch2_inflows).

### 2.4.1 The operations envelope and schedules {#fvq_forcinginput}

Seven component arguments share one JSON envelope: `meteorology`, `open_boundaries`, `sources`,
`structures`, `outlet_groups`, `internal_transfers` and `reaction_deck`. Each is parsed by
`OperationsArgument` ([src/component/operationsargument.cpp](../../../../src/component/operationsargument.cpp))
and validated as a whole by `configureOperations`
([src/forcing/operationsconfiguration.cpp](../../../../src/forcing/operationsconfiguration.cpp)).

Format:
```json
"<section>": {
  "schema": "fvqual.operations/1.0",
  "section": "<section>",
  "value": <object, array or string>
}
```

Parameters:

| Key | Type | Required | Meaning |
|---|---|---|---|
| `schema` | string | yes | Must be `fvqual.operations/1.0`. |
| `section` | string | yes | Must equal the argument name it is given under. |
| `value` | object (`meteorology`), string (`reaction_deck`), array (all others) | yes | The section's content. |

Remarks:
- The envelope must have exactly these three keys; any other key, a missing key or a `section` that
  does not match is refused with `expected fvqual.operations/1.0 with matching section and value`.
- In a composition the envelope must be written inline. An `{"@uri": "…"}` reference is passed to
  the argument as a one-key JSON object and refused with the same message. (The argument reads a
  file only when a host initializes it directly from a file path through the C++ API.)
- An omitted section is empty: `{}` for `meteorology`, `""` for `reaction_deck`, `[]` for the rest.
- Every record of every array section has an `id`. IDs must be nonempty and unique across **all**
  sections together, so a source and a structure cannot share a name.
- Unknown keys in a record are refused with `unknown operation field: <key>`. Numeric keys must be
  JSON numbers and finite; column keys must be JSON integers between 0 and the number of faces − 1.
- The whole configuration is validated when the component initializes, by building a scratch copy of
  the model and running its setup; a rejected record stops the run before any time step, with its
  message prefixed by `configuring reservoir operations: `. Operations are installed once, before
  the first step.

#### Schedules {#fvq_engine_ch2_schedule}

Sources, structures, outlet groups, transfers and open boundaries accept a `schedule`: an array of
records that change named controls at given times.

```json
"schedule": [
  {"time_s": 0,   "<control>": value, ...},
  {"time_s": 600, "<control>": value, ...}
]
```

- `time_s` is elapsed seconds since the start of the run. The first record must be at 0 and times
  must increase strictly.
- A value holds from its time until the next record: controls are piecewise constant, not
  interpolated. The solver ends an internal step at every record time, so a change takes effect
  exactly at its time even inside a coupling interval.
- Every control named in any record must appear in **every** record. A control missing from one
  record is refused with the JSON library's text, for example
  `[json.exception.out_of_range.403] key 'stage_m' not found`.
- The schedule's time-0 values replace the record's static values for the same controls from the
  start of the run.
- For sources and open boundaries a schedule may also carry `temperature_c` and `concentrations`.
  The species in the first record's `concentrations` are the scheduled species, and every record must
  list the same number of species.
- The controls each section accepts are listed with the section. A name that is not one of them is
  refused with `unsupported scheduled control: <name>`.

**Object form and interpolation.** A schedule may also be an object:

```json
"schedule": {"interpolation": "linear", "records": [ {"time_s": 0, ...}, ... ]}
```

`records` is the array above; `interpolation` is `step` (hold, the default and the array form's
rule) or `linear`, which varies every control linearly between records. The solver still ends an
internal step at every record, and samples a linear ramp at the start of each internal step, so a
ramp between daily records is followed at the internal-step resolution. Scheduled magnitudes,
openings and concentrations are checked at the records; linear interpolation keeps them inside the
same bounds.

**Series form.** Instead of records, a schedule may name series of the `timeseries` section
(@ref fvq_engine_ch2_timeseries "2.4.5"):

```json
"schedule": {"@series": {"discharge_m3_s": "qin_colorado", "temperature_c": "tin_colorado",
                         "concentrations": {"tds": "cin_colorado"}}}
```

The component expands it before validation into the object form: the records are the union of the
named series' sample times inside the run (0 is always a record), each holding every control's value
at that time, and `interpolation` is `linear` when every named series is linear and `step` otherwise
(an explicit `"interpolation": "step"` may be added; `linear` with a step series is refused). A row
names series for every control or lists records; mixing the two forms is refused. The argument
serializes the unexpanded form, so a composition round-trips.

Messages:
`expected fvqual.operations/1.0 with matching section and value`; `incorrect operation value shape`;
`operations require JSON or a local JSON file`; `operation must be an object`;
`unknown operation field: <key>`; `<key> requires a number`; `<key> must be finite`;
`<key> requires a zero-based column index`; `<key> is outside the reservoir mesh`;
`operation IDs must be nonempty and unique: <id>`; `<section> must be an array`;
`schedule records must be an array`; `schedule has no records`; `schedule record must be an object`;
`schedule of '<id>' record <n> lacks <key>`;
`unsupported scheduled control: <name>`; `schedule times must increase from zero in elapsed seconds`;
`scheduled values must be finite numbers`; `scheduled magnitude/concentration must be nonnegative`;
`schedule concentrations must be an object`; `unregistered scheduled species: <id>`;
`each schedule row must contain the same species`;
`operations must be installed once before advancing`;
`unknown schedule field: <key> (a schedule is an array of records, or an object with records and interpolation)`;
`schedule object needs records`; `schedule interpolation must be linear or step`;
`<section> '<id>': unknown series '<id>'`;
`<section> '<id>': a schedule names series for every control, or lists records; it cannot mix the two (unknown field '<key>')`;
`<section> '<id>': a linear schedule cannot use a step series; set the schedule's interpolation to step`.

### 2.4.2 Section: `meteorology` {#fvq_engine_ch2_meteorology}

Purpose:
Supplies the weather that drives surface heat exchange (net shortwave with penetration, atmospheric
longwave, back radiation, evaporation and conduction) and wind stress, and sets the exchange
coefficients. Any nonempty `meteorology` value switches the surface heat budget on. The formulation is
in @ref fvq_energy.

Format:
```json
"meteorology": {
  "schema": "fvqual.operations/1.0",
  "section": "meteorology",
  "value": {
    "values":  { "<weather field>": number or [one per column], ... },
    "records": [ {"time_s": 0, "<weather field>": ...}, {"time_s": t1, ...} ],
    "coefficients": { "<coefficient>": number, ... },
    "solar_attenuation_m_inv": number
  }
}
```

Parameters — section keys:

| Key | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `values` | object | | defaults below | weather fields only | no | The weather at time 0, and the starting point for every record. |
| `records` | array of objects | | one record at 0 from `values` | first `time_s` 0, increasing | no | Weather changes over time. |
| `coefficients` | object | | defaults below | | no | Calibration constants of the exchange formulas. |
| `solar_attenuation_m_inv` | number | 1/m | 0.45 | ≥ 0 | no | Background light extinction of the water for penetrating shortwave in the heat budget (W2's EXH2O). |

Parameters — weather fields (in `values` and in each record):

| Key | Units | Default | Valid range | Meaning |
|---|---|---|---|---|
| `air_temperature_c` | °C | 20 | > −273.15 | Dry-bulb air temperature. |
| `dew_point_c` | °C | 10 | > −273.15 | Dew-point temperature; sets the air vapor pressure. |
| `wind_speed_m_s` | m/s | 2 | ≥ 0 | Wind speed at `wind_height_m`. |
| `wind_towards_rad` | rad | 0 | finite | Direction the wind blows **towards**, from the mesh +x axis, counterclockwise. |
| `cloud_fraction` | – | 0 | 0 to 1 | Fraction of sky covered (not tenths). |
| `shortwave_w_m2` | W/m² | 0 | ≥ 0 | Incident shortwave at the surface, before albedo. |
| `pressure_pa` | Pa | 101325 | > 0 | Atmospheric pressure. |
| `albedo` | – | 0.06 | 0 to 1 | Fraction of incident shortwave reflected. |
| `time_s` | s | | ≥ 0 | Record time (required in records; accepted and ignored in `values`). |

Parameters — coefficients:

| Key | Units | Default | Valid range | Meaning |
|---|---|---|---|---|
| `surface_absorption` | – | 0.45 | 0 to 1 | Fraction of net shortwave absorbed in the surface layer; the rest penetrates (W2's BETA). |
| `water_emissivity` | – | 0.97 | 0 to 1 | Emissivity for back radiation. |
| `longwave_reflection` | – | 0.03 | 0 to 1 | Fraction of atmospheric longwave reflected. |
| `evaporation_a` | W/(m²·Pa) | 6.901e-2 | ≥ 0 | Constant term of the wind function *f*(*U*) = *a* + *b* *U*^*n*. |
| `evaporation_b` | W/(m²·Pa·(m/s)^*n*) | 3.450e-3 | ≥ 0 | Wind term of the wind function. |
| `wind_exponent` | – | 2 | ≥ 0 | Exponent *n* of the wind function. |
| `wind_height_m` | m | 10 | > `wind_roughness_m` | Height of the stated wind speed. |
| `evaporation_height_m` | m | 10 | > `wind_roughness_m` | Height the wind function is calibrated for; the wind is moved to it with a logarithmic profile. Equal heights disable the conversion. |
| `wind_roughness_m` | m | 0.01 | > 0 | Roughness length of that profile. |
| `psychrometric_pa_k` | Pa/K | 66.1 | > 0 | Psychrometric constant at standard pressure, scaled by the actual pressure. |
| `air_density_kg_m3` | kg/m³ | 1.225 | > 0 | Air density for wind stress. |
| `drag_coefficient` | – | 1.3e-3 | ≥ 0 | Surface drag coefficient for wind stress. |

The default wind-function coefficients are CE-QUAL-W2's DeGray form, 9.2 + 0.46 *W*² in
W/(m²·mmHg), divided by 133.322 Pa/mmHg (`Hydro::Meteorology` in
[include/fvqual/hydro/heatbudget.h](../../../../include/fvqual/hydro/heatbudget.h)).

#### Spatial and time-varying weather {#fvq_decks}

- **Uniform or per column.** A number applies to every column. An array must have exactly one value
  per face, in face order (`face_ids` order for a package, column index for the generated basin). A
  one-element array on a three-face mesh is refused. Only the eight weather fields may vary by
  column; the coefficients are single values.
- **Records accumulate.** Each record starts from the weather in force before it (`values`, then
  every earlier record) and overwrites only the fields it lists. A record that lists only `time_s`
  repeats the previous weather. A record may switch a field from uniform to per column and back.
- **Piecewise constant.** A record's weather holds from its `time_s` until the next record. Records
  are not interpolated; supply them at the resolution the weather needs.
- **Records from series.** `records` may be `{"@series": {"<weather field>": "<series id>", ...}}`,
  naming series of the `timeseries` section (@ref fvq_engine_ch2_timeseries "2.4.5"); a field may
  instead be `{"series": "<id>", "scale_per_column": [k0, k1, ...]}`, which writes the sampled
  value times each factor as a per-column array (W2's wind sheltering). The records are the union of
  the series' sample times inside the run, 0 first, and are still piecewise constant. The object may
  carry no other key.
- **Wind direction.** A meteorological bearing gives the direction the wind comes *from*, in
  degrees clockwise from north. On a mesh whose +x axis points east and +y north, the FVQual value
  is \f$ \alpha = -90^\circ - \theta_\mathrm{from} \f$ converted to radians: a north wind
  (θ = 0°) is −π/2, a west wind (θ = 270°) is 0 (mod 2π). Wind speed and direction drive both the
  latent and sensible fluxes and the wind stress
  \f$ (\tau_x, \tau_y) = \rho_a C_D W^2 (\cos\alpha, \sin\alpha) \f$.

Remarks:
- The penetrating part of net shortwave is spread down each column by a Beer–Lambert march with
  `solar_attenuation_m_inv`; it is not the light field that reaction-deck rate laws read as
  `__LIGHT__` (@ref fvq_engine_ch2_deck_variables).
- Weather terms are reported, cumulatively in J, as `budget_heat_shortwave`,
  `budget_heat_longwave_in`, `budget_heat_back_radiation`, `budget_heat_latent` and
  `budget_heat_sensible` (Chapter 4, @ref fvq_engine_ch4_budgets).

Example:
The `forcing-weather` example: a generated 300 m × 50 m × 6 m basin of three columns at 16 °C, with
uniform air, per-column wind, 500 W/m² of sun for 15 minutes and then a per-column air temperature and
no sun:

@verbinclude forcing-weather/case.json

The run records six 300 s intervals. At 900 s and at 1800 s the heat budget reads:

```text
900,budget_heat_initial,0,6027840000000
900,budget_heat_residual,0,0.0019492581486701965
900,budget_heat_shortwave,0,6277499999.999999
900,budget_heat_longwave_in,0,4669903881.7980471
900,budget_heat_back_radiation,0,-5191822201.4293642
900,budget_heat_latent,0,-265383878.76287499
900,budget_heat_sensible,0,466901256.25844049
1800,budget_heat_shortwave,0,6277499999.999999
1800,budget_heat_longwave_in,0,9062663526.2587166
1800,budget_heat_back_radiation,0,-10384900252.030697
1800,budget_heat_latent,0,-533204580.01886922
1800,budget_heat_sensible,0,705421276.61724842
```

Two values check by hand. The initial heat is 16 °C × 90,000 m³ × 1000 kg/m³ × 4186 J/(kg·K)
= 6.02784 × 10¹² J. The shortwave is (1 − 0.07) × 500 W/m² × 15,000 m² × 900 s = 6.2775 × 10⁹ J, and
it stops growing after 900 s because the second record sets the sun to 0.

Messages:
`meteorology requires temperature`; `solar attenuation must be nonnegative`;
`<coefficient> must be nonnegative`; `radiation fractions must be in [0,1]`;
`invalid meteorology heights, density or psychrometric coefficient`;
`meteorology array must match reservoir column count`; `weather values must be finite`;
`wind and shortwave must be nonnegative`; `cloud and albedo must be fractions`;
`pressure must be positive`; `temperature must exceed absolute zero`;
`meteorology records must be an array`; `meteorology records are empty`; `weather records must increase from time_s = 0`;
`unknown operation field: <key>`; and, when combined with another weather source,
`Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`

### 2.4.3 Argument: `met_air_temperature` {#fvq_engine_ch2_met_air}

Purpose:
A whole-run air-temperature record for a standalone run. Supplying it switches the surface heat budget
on with every other weather variable at its default.

Format:
```json
"met_air_temperature": {"times": [t0, t1, ...], "values": [T0, T1, ...]}
"met_air_temperature": {"@uri": "air.csv"}
"met_air_temperature": {"@uri": "air.json"}
```

Parameters:

| Item | Type | Units | Valid range | Required | Meaning |
|---|---|---|---|---|---|
| `times` | number array | days since the start of the run | strictly increasing | yes | Sample times on the model's own clock (elapsed days, not Julian days). |
| `values` | number array | °C | same length as `times` | yes | Air temperature at each time. |
| CSV file | text | days, °C | | | First line is a header and is skipped; each later line is `time,value`. |
| JSON file | text | | | | An object with `times` and `values`, as above. |

Remarks:
- At the start of each coupling interval the component reads the series at the current model time,
  interpolating linearly, and applies that value to every column for the whole interval. A series that
  changes faster than `coupling_interval_s` is sampled, not followed.
- The series is not extrapolated, so it must cover the whole run, from day 0 to at least
  `duration_s` / 86400. A shorter one is refused while the composition loads, with
  `met_air_temperature covers days <first> to <last>; it must cover the run, day 0 to <end>`, unless a
  wired `air_temperature` input supplies the air temperature instead.
- With the series alone, dew point is 10 °C, wind 2 m/s towards +x, cloud 0, shortwave 0, pressure
  101325 Pa and albedo 0.06, with the default coefficients and a solar attenuation of 0.45 1/m. Use
  `meteorology` to set any of them.
- The optional keys `timeKind`, `intervalLength`, `timeInterpolation` and `timeExtrapolation` are
  stored with the series but do not change how the component samples it.
- An empty series does nothing. The series and the `meteorology` section are mutually exclusive.

Example:
The `forcing-air-series` example gives a 15 °C basin a one-hour record that rises from 10 °C to 20 °C
in the first half hour, once from a file and once inline; both runs record the same budget.

@verbinclude forcing-air-series/air.csv

```text
900,budget_heat_sensible,0,-246152208.53181159
1800,budget_heat_sensible,0,-245556981.89980331
2700,budget_heat_sensible,0,1627513.866520161
3600,budget_heat_sensible,0,248979954.91001734
```

The sensible flux shows the sampling: the first interval uses the 10 °C air at 0 s (water loses heat),
the second the 15 °C air at 900 s (no net conduction), and the last two the 20 °C air at 1800 s and
2700 s.

Messages:
`Expected JSON object with "times" and "values" arrays`; `times/values must have equal length`;
`TimeSeries: times must be strictly increasing`; `Failed to load CSV file: <path>`;
`Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`

### 2.4.4 Section: `open_boundaries` {#fvq_engine_ch2_ob}

Purpose:
Opens exterior mesh edges: a prescribed inflow per meter of edge, a prescribed water-surface
elevation, or a zero-gradient (transmissive) edge. Every edge not named by an open boundary is a
reflective wall. Water that crosses an open edge carries the composition the boundary prescribes when
it enters, and the receiving column's own values when it leaves. The external-mode treatment is in
@ref fvq_external.

Format:
```json
"open_boundaries": {
  "schema": "fvqual.operations/1.0",
  "section": "open_boundaries",
  "value": [
    {"id": "river", "type": "inflow", "node_pairs": [[a, b], ...],
     "specific_discharge_m2_s": q, "supercritical_depth_m": h,
     "temperature_c": T, "concentrations": {"<species>": c, ...},
     "schedule": [ ... ]},
    {"id": "lake", "type": "stage", "node_pairs": [[a, b]], "stage_m": z},
    {"id": "spill", "type": "transmissive", "node_pairs": [[a, b]]},
    {"id": "dike", "type": "wall", "node_pairs": [[a, b]]}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `id` | string | | | unique across all operations | yes | Boundary name. |
| `type` | string | | | `inflow`, `stage`, `transmissive`, `wall` | yes | Hydraulic treatment. |
| `node_pairs` | array of [integer, integer] | node index | | nonempty; each an exterior edge, used once | yes | Edges the boundary covers, by their two zero-based package node indices in either order. |
| `specific_discharge_m2_s` | number | m²/s | 0 | ≥ 0 | for `inflow` | Inflow per meter of edge, positive into the domain. The total is this times the summed edge length. |
| `stage_m` | number | m | 0 | finite | for `stage` | Water-surface elevation in the mesh datum. |
| `supercritical_depth_m` | number | m | 0 | ≥ 0 | no | Inflow depth for a supercritical inflow; 0 leaves the depth to the interior. |
| `temperature_c` | number | °C | ambient | finite | no | Temperature of entering water. |
| `concentrations` | object | species units | ambient | finite, ≥ 0, transported species | no | Concentrations of entering water. |
| `schedule` | array | | | see @ref fvq_engine_ch2_schedule | no | Controls: `specific_discharge_m2_s`, `stage_m`, `temperature_c`, `concentrations`. |

Remarks:
- **Inflow.** With *q* > 0 the edge imposes the discharge; the boundary depth comes from the
  outgoing Riemann invariant of the interior (subcritical), or is `supercritical_depth_m` when that
  is positive. With *q* = 0 the edge is a wall. *q* may not be negative: use a stage or
  transmissive boundary to let water leave. A negative value in a schedule is not checked when the
  run starts: it stops the run when its record time is reached, and `fvqual run` then prints the
  component's reason after `workflow error: component '<id>' failed during update`.
- **Stage.** The edge imposes the stage and the velocity comes from the outgoing invariant, so
  water enters or leaves as the interior surface is below or above the stage. When the interior flow
  leaves supercritically the stage is not applied. A stage at or below the bed of the adjacent face
  (plus the dry depth) makes the edge a wall.
- **Transmissive** copies the interior depth and velocity outward. **Wall** reflects the normal
  velocity, which is also what every unnamed edge does.
- **Composition.** `temperature_c` and `concentrations` apply to water entering through any
  boundary type. A species not listed, and temperature when `temperature_c` is absent, enter at the
  ambient value: the placement-weighted mean of the receiving column, which changes volume and not
  concentration. Water leaving carries the column's own values. Entering water is placed in the
  column by density (it sinks to the first layer at least as dense as itself); leaving water is
  drawn uniformly over the depth.
- **Edges.** Each pair must be an edge with one adjacent face. An edge may belong to one boundary
  only. A boundary may span edges of several faces; the specific discharge applies per meter along
  all of them.
- **Package boundary rows.** Every non-`WALL` row of a package must appear in some `node_pairs`
  (@ref fvq_engine_ch2_mesh_boundaries).
- **Accounting.** Boundary exchange is reported as `budget_<family>_boundary_in` and
  `budget_<family>_boundary_out` for water, heat and every species (Chapter 4).

Example:
The `forcing-boundaries` example opens four edges of a generated 400 m × 20 m × 3 m channel of four
columns. In the generated basin the nodes along the south side are 0 to 4 and along the north side 5 to
9, so the west end is `[0, 5]` and the east end `[4, 9]`:

@verbinclude forcing-boundaries/case.json

```text
2,budget_water_boundary_in,0,0.80000005037794675
2,budget_tracer_boundary_in,0,0.00080000005037790555
4,budget_water_boundary_in,0,1.8000001365033016
4,budget_tracer_boundary_in,0,0.0024000002030503628
6,inventory_tracer,0,0.0048000004113152844
6,water_volume,0,24005.17508919994
6,budget_water_residual,0,7.2759576141834259e-12
6,budget_water_boundary_in,0,5.1750984336784907
6,budget_water_boundary_out,0,9.2337450748756805e-06
6,budget_tracer_boundary_in,0,0.0048000004113152852
```

The tracer checks by hand. The river delivers 0.02 m²/s × 20 m × 3 s = 1.2 m³ at 0.001 kg/m³
before the schedule change at 3 s and 0.03 m²/s × 20 m × 3 s = 1.8 m³ at 0.002 kg/m³ after it:
0.0012 + 0.0036 = 0.0048 kg, the inventory at 6 s. The water inflow also includes what the lake edge admits once its stage rises to
0.01 m at 4 s; that water enters at the ambient tracer concentration of the east column, which is still
about zero.

Messages:
`unknown boundary type`; `boundary depth must be nonnegative`;
`boundary needs zero-based endpoint node pairs`; `boundary node pair needs two integer indices`;
`boundary pair is not an exterior reservoir edge`; `boundary edge assigned more than once`;
`an inflow's specific discharge is positive into the domain; use a Stage or Transmissive boundary to let water leave`
(static value) and `an inflow's specific discharge is positive into the domain` (a scheduled value,
checked when the run is configured); `boundary temperature requires temperature`;
`concentrations require a species/value object in registered units`;
`unregistered concentration: <id>`; `inflow concentrations must be transported species`;
`concentrations must be finite and nonnegative`; `boundary '<id>' has no edges`;
`edge <e> already carries a boundary condition`; and the schedule messages of
@ref fvq_forcinginput.

### 2.4.5 Section: `timeseries` {#fvq_engine_ch2_timeseries}

Purpose:
Names the files that hold forcing and boundary series, so a schedule or the weather records can be
driven from a gauge record, a CE-QUAL-W2 `.npt` deck or a SWMM `.dat` file instead of inline
numbers. The series are read when the component initializes and converted to elapsed seconds on the
model clock; the solver sees ordinary records (@ref fvq_engine_ch2_schedule).

Format:
```json
"timeseries": {
  "schema": "fvqual.operations/1.0", "section": "timeseries",
  "value": [
    {"id": "qin_colorado", "file": "w2/Qin_br1.npt", "column": "FLOW", "time": {"kind": "jday", "year": 2001}},
    {"id": "page_air", "file": "met/page_hourly.csv", "column": "TAIR", "interpolation": "step"},
    {"id": "release", "file": "swmm/release.dat", "interpolation": "step", "coverage": "clamp"},
    {"id": "stage", "file": "stage.json", "scale": 0.3048}
  ]
}
```

Parameters:

| Key | Type | Default | Valid values | Required | Meaning |
|---|---|---|---|---|---|
| `id` | string | | nonempty, unique among series | yes | The name schedules and records use. |
| `file` | path | | | yes | Relative to the composition's directory, absolute, or a `file:` URI. |
| `format` | string | from the extension | `csv`, `w2-npt`, `swmm-dat`, `json` | no | File grammar (below). `.csv`, `.npt`, `.dat` and `.json` need no `format`. |
| `column` | string or integer | first data column | a header name, or a 1-based data column | no | Which column holds the values. A string is tried as a header name first, then as digits. `swmm-dat` has one column. |
| `time.kind` | string | `datetime` (csv, dat), `jday` (npt), `elapsed_s` (json) | `datetime`, `elapsed_s`, `elapsed_day`, `jday` | no | How the time column is read. |
| `time.year` | integer | | | for `jday` | Year of Julian day 1 (CE-QUAL-W2's `TMSTRT` year). Day 244.0 of 2001 is 2001-09-01 00:00. |
| `time.utc_offset_h` | number | 0 | finite | no | Offset of the file's wall clock from UTC; `-7` for a Mountain Standard Time record. The model clock is UTC. |
| `scale`, `offset` | number | 1, 0 | finite, `scale` nonzero | no | Unit conversion `value * scale + offset` (cubic feet to cubic meters, Fahrenheit to Celsius). |
| `interpolation` | string | `linear` | `linear`, `step` | no | Between samples: a linear ramp, or the earlier value held. |
| `coverage` | string | `strict` | `strict`, `clamp` | no | `strict` refuses a series that starts after elapsed 0 or ends before `duration_s`; `clamp` holds the first and last values outside the record (W2's rule). |

File grammars (the TimeSeriesProvider component of HydroCoupleComponents reads the same three):

| Format | Rows | Time column | Columns |
|---|---|---|---|
| `csv` | comma separated; blank lines and lines starting with `#` or `;` skipped; a first row whose second field is not a number is the header | first field: calendar text (`datetime`), or a number read per `time.kind` | header names, else `COL1`, `COL2`, ... |
| `w2-npt` | title lines, a header line (`JDAY FLOW TEMP`), whitespace rows | Julian day of `time.year` | header names after `JDAY` (`IO::W2TimeSeries`) |
| `swmm-dat` | `;` comments; `MM/DD/YYYY HH:MM:SS value` (or `date value`) | calendar text | one |
| `json` | `{"times": [...], "values": [...]}` or `{"records": [{"time": t, "value": v}, ...]}` | numbers per `time.kind`; a string `time` is calendar text | one |

Calendar text: `MM/DD/YYYY[ HH:MM[:SS]]` or `YYYY-MM-DD[[ T]HH:MM[:SS]][Z|+HH:MM|-HH:MM]`; UTC
without a zone.

Remarks:
- Times must not decrease. A repeated time is read as a jump: the earlier value holds until a
  millisecond before it.
- A W2 `.npt` data line whose 8-character fields run together (`0.086460.132289`, two values with
  no space between them) is split on the 8-character grid before it is read.
- Elapsed seconds are formed from whole days and seconds of the day and rounded to the millisecond,
  so a 15-minute record read from dates lands exactly on multiples of 900 s.
- Under `fvqual run` the composition's directory is the reference directory; a host that creates the
  component directly resolves a relative `file` against its own reference directory, or the working
  directory when it sets none. Through the C API (`fvq_sim_configure_json`) the configuration may
  carry `epoch_julian_day` and `reference_directory` beside the sections; the run length is unknown
  there, so a strict series is checked at its start only.
- A series that is never referenced is still read and checked.
- Interpolating a schedule linearly is a property of the schedule, decided from the series it names
  (2.4.1); weather records are piecewise constant whatever the series says.

Example:
The `forcing-series-files` example drives a density-matched source from a CSV discharge record and a
W2 `.npt` temperature deck, a release pump from a SWMM `.dat` schedule, and the weather from a CSV
with per-column wind sheltering; `case-inline.json` writes the same forcing inline and records the same
budgets:

@verbinclude forcing-series-files/case.json

@verbinclude forcing-series-files/river.csv

@verbinclude forcing-series-files/river_temperature.npt

@verbinclude forcing-series-files/release.dat

Messages (each prefixed `timeseries '<id>': ` unless noted; at payload time after
`composition failed: Component "<id>", argument "<section>": ` when the component validates its
operations, and at preparation under `configuring reservoir operations: `):
`a timeseries row must be an object`; `unknown timeseries field: <key>`;
`a timeseries row needs a nonempty id`; `file is required`;
`format must be csv, w2-npt, swmm-dat or json`; `column must be a header name or a 1-based index`;
`time must be an object`; `unknown time field: <key>`;
`time.kind must be datetime, elapsed_s, elapsed_day or jday`; `time.year must be an integer`;
`time.utc_offset_h must be a number`; `scale must be a finite nonzero number`;
`offset must be a finite number`; `interpolation must be linear or step`;
`coverage must be strict or clamp`; `cannot open '<file>'`;
`cannot infer the format of '<file>' from its extension; set format to csv, w2-npt, swmm-dat or json`;
`(<file>):<line>: a row needs a time and at least one value`;
`(<file>):<line>: cannot read '<token>' as a time (set time.kind for elapsed or Julian-day files)`;
`(<file>):<line>: cannot read '<token>' as a number`;
`(<file>):<line>: row has <n> values but the series is column <k>`;
`(<file>):<line>: expected 'date time value' (or 'date value')`; `(<file>): column '<name>' not found (columns: ...)`;
`(<file>): column <k> is outside 1 to <n>`; `(<file>): no data rows`; `(<file>): times must increase (sample <i>)`;
`(<file>): sample <i> is not finite`; `time.year is required for Julian-day files`;
`the series covers <t0> to <t1> s on the model clock but the run needs 0 to <duration> s; set coverage: clamp to hold the end values`;
`timeseries must be an array`; `timeseries ids must be unique: <id>`.

## 2.5 Operations Configuration {#fvq_engine_ch2_operations}

Operations add and remove water at named columns: `sources` (tributaries, outfalls, intakes,
seepage, rain), `structures` (weirs, orifices, pipes and pumps whose discharge follows the water
level), `outlet_groups` (several structure ports sharing a release and a temperature target) and
`internal_transfers` (water moved from one column to another). Each is an operations section in the
envelope of @ref fvq_forcinginput, with the schedule rules of @ref fvq_engine_ch2_schedule. The records
are read by `configureOperations`
([src/forcing/operationsconfiguration.cpp](../../../../src/forcing/operationsconfiguration.cpp)) and
become sources in `SourceSet` ([src/forcing/sources.cpp](../../../../src/forcing/sources.cpp)),
`StructureSet` ([src/forcing/structures.cpp](../../../../src/forcing/structures.cpp)),
`OutletGroupSet` ([src/forcing/outletgroups.cpp](../../../../src/forcing/outletgroups.cpp)) and
`TransferSet` ([src/forcing/transfers.cpp](../../../../src/forcing/transfers.cpp)). The hydraulic and
withdrawal relations are in @ref fvq_controls.

Conventions for every section:

- `column` is a zero-based face index: the face order of the mesh package (`face_ids`), or the
  column index of the generated basin (0 at x = 0). Columns are JSON integers; `1.0` is refused.
- Discharges are total volumetric rates in m³/s, not rates per meter.
- Elevations are meters in the mesh datum, positive up.
- `temperature_c` and `concentrations` describe water **entering** the reservoir. Water leaving
  always carries the values of the cells it is drawn from.
- Each step the solver rates transfers first, then outlet groups, then structures, then distributes
  every source over its column's layers by its placement, from the current density field.

### 2.5.1 Vertical placement {#fvq_engine_ch2_placement}

A placement decides which layers of a column receive or lose a source's water.

| `placement` | Direction | Layers used |
|---|---|---|
| `uniform` | either | Every layer, in proportion to its thickness. |
| `surface` | either | The top layer. |
| `bed` | either | The bottom layer. |
| `elevation` | either | The one layer whose center is nearest `elevation_m` (`from_elevation_m`, `to_elevation_m` for transfers). |
| `density-matched` | inflow only | The first layer, from the surface down, whose density is at least that of the inflow (computed from `temperature_c`); the bottom layer if none is. A cold inflow plunges, a warm one stays on top, and the layer is found again every step. |
| `selective-withdrawal` | outflow only | A withdrawal zone around the layer nearest the outlet elevation, whose extent follows from the discharge and the local stratification (point sink, or line sink when the width is positive), after Bohan and Grace (1973) and Smith et al. (1987). The zone is recomputed every step. |

Remarks:
- A `selective-withdrawal` source given a positive discharge, or a `density-matched` source given a
  negative one, is refused, statically and in its schedule.
- The withdrawal zone uses the outlet width (`withdrawal_angle_rad` is accepted and stored, default
  π, but does not yet change the zone; hydrodynamics reference §10.3): `width_m` for sources and transfer intakes, `outlet_width_m` for
  structures. A width of 0 is a point sink. Within 0.1 of the depth from the surface or the bed the
  boundary-interference coefficient doubles.
- The internal time step is limited so that the gross withdrawal from any cell in one step stays
  below a Courant fraction of that cell's volume.

### 2.5.2 Section: `sources` {#fvq_engine_ch2_sources}

Purpose:
Prescribed inflows and withdrawals at a column: tributaries, outfalls, intakes, rain, evaporation or
seepage, each with a vertical placement and, for inflows, a temperature and composition.

Format:
```json
"sources": {
  "schema": "fvqual.operations/1.0",
  "section": "sources",
  "value": [
    {"id": "river", "column": 0, "discharge_m3_s": 0.5, "placement": "density-matched",
     "temperature_c": 9, "concentrations": {"tracer": 0.002},
     "schedule": [{"time_s": 0, "discharge_m3_s": 0.5}, {"time_s": 3600, "discharge_m3_s": 0.3}]}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `id` | string | | | unique across all operations | yes | Source name. |
| `column` | integer | index | | 0 to faces − 1 | yes | Receiving or supplying column. |
| `discharge_m3_s` | number | m³/s | 0 | finite; > 0 adds water, < 0 removes it | no | Volumetric rate. |
| `placement` | string | | `uniform` | see 2.5.1 | no | Vertical placement. |
| `elevation_m` | number | m | 0 | finite | for `elevation`, `selective-withdrawal` | Inlet or outlet elevation. |
| `width_m` | number | m | 0 | ≥ 0 | no | Outlet width for `selective-withdrawal`; 0 is a point sink. |
| `withdrawal_angle_rad` | number | rad | π | > 0 | no | Horizontal angle the outlet draws from, for `selective-withdrawal`. |
| `temperature_c` | number | °C | | finite | when the source can add water | Inflow temperature, in the row or in every schedule record. Ignored for a withdrawal. |
| `concentrations` | object | species units | 0 for every species | finite, ≥ 0, transported species | no | Inflow concentrations, by species ID. Ignored for a withdrawal. |
| `schedule` | array | | | | no | Controls: `discharge_m3_s`, `temperature_c`, `concentrations`. |

Remarks:
- **Defaults differ from open boundaries.** A source that can add water (a positive
  `discharge_m3_s`, `density-matched` placement, or a schedule that turns the discharge positive)
  must give `temperature_c`, in the row or in every schedule record; otherwise configuration stops
  with `source '<id>' can add water, so it needs temperature_c`. Every species not listed enters at 0. An open boundary without them enters
  at the ambient values (@ref fvq_engine_ch2_ob).
- A schedule may change the sign of `discharge_m3_s` for `uniform`, `surface`, `bed` and `elevation`
  placements: the same source can switch between inflow and withdrawal.
- Concentration values are in the units the species was declared with (`kg/m3` for
  `conservative_species`; the deck units for reaction-deck species). Temperature cannot be listed in
  `concentrations`; use `temperature_c`.
- Sources are reported in `budget_<family>_source_in` and `budget_<family>_source_out`.

Example:
The `ops-sources` example gives a stratified 300 m × 50 m × 8 m basin (20, 16, 12, 8 °C from the
surface down) six sources, one of each placement:

@verbinclude ops-sources/case.json

```text
60,water_volume,0,120010.5
60,budget_water_source_in,0,34.800000000000004
60,budget_water_source_out,0,24.300000000000004
60,budget_heat_source_in,0,1406496000
60,budget_tracer_source_in,0,0.060000000000000005
120,water_volume,0,120008.99999999999
120,budget_water_source_in,0,57.60000000000003
120,budget_water_source_out,0,48.599999999999994
120,budget_tracer_source_in,0,0.078000000000000014
120,inventory_tracer,0,0.077999999113762222
```

By 60 s the inflows have added (0.5 + 0.02 + 0.01 + 0.05) × 60 = 34.8 m³ and the seepage and intake
have removed (0.005 + 0.4) × 60 = 24.3 m³. Their heat is (0.5 × 9 + 0.02 × 20 + 0.01 × 15 + 0.05 × 11)
× 60 m³·°C × 4.186 × 10⁶ J/(m³·K) = 1.406496 × 10⁹ J. The 9 °C river plunges to the 8 °C bed layer;
after its schedule changes it to 18 °C at 60 s it enters the second layer (16 °C) instead. The tracer
field of column 0 at 30 s and 120 s shows the move:

```text
30,tracer,0,1.9679681127878452e-20
30,tracer,1,4.7328453104291242e-14
30,tracer,2,1.1257556826121442e-09
30,tracer,3,2.9981007176113593e-06
120,tracer,0,3.360491575286915e-10
120,tracer,1,1.7984063285786733e-06
120,tracer,2,6.3058299675694526e-09
120,tracer,3,5.9902388046733484e-06
```

Messages:
`source column index must be non-negative`;
`selective withdrawal describes an outflow; use "density-matched" placement for an inflow that finds its own level`;
`density-matched placement describes an inflow; use "selective-withdrawal" placement for an outflow`;
`source discharge must be finite`; `invalid withdrawal width/angle`;
`scheduled discharge contradicts placement`; `source '<id>' can add water, so it needs temperature_c`; `unknown placement: <name>`;
`unregistered concentration: <id>`; `inflow concentrations must be transported species`;
`concentrations must be finite and nonnegative`;
`concentrations require a species/value object in registered units`; and at run time
`a selective withdrawal cannot be given a positive discharge`,
`a density-matched inflow cannot be given a negative discharge`.

### 2.5.3 Section: `structures` {#fvq_engine_ch2_structures}

Purpose:
Outlet works and pumps whose discharge is computed every barotropic substep from the water level in
their column: weirs, orifices (gates), pipes (culverts) and pumps, with optional level control and a
requested release.

Format:
```json
"structures": {
  "schema": "fvqual.operations/1.0",
  "section": "structures",
  "value": [
    {"id": "spillway", "type": "weir", "column": 1, "crest_elevation_m": -0.2, "width_m": 10},
    {"id": "gate", "type": "orifice", "column": 1, "crest_elevation_m": -6, "area_m2": 0.5,
     "opening": 0.5, "schedule": [{"time_s": 0, "opening": 0.5}, {"time_s": 600, "opening": 1}]},
    {"id": "drawdown", "type": "pump", "column": 1, "capacity_m3_s": -0.2,
     "start_elevation_m": -0.01, "stop_elevation_m": -0.05}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Used by | Meaning |
|---|---|---|---|---|---|---|
| `id` | string | | | unique across all operations | all | Structure name; outlet groups refer to it. |
| `type` | string | | | `weir`, `orifice`, `pipe`, `pump` | all | Rating law. Required. |
| `column` | integer | index | | 0 to faces − 1 | all | Upstream column. Required. |
| `crest_elevation_m` | number | m | 0 | finite | weir, orifice, pipe | Weir crest, orifice center or pipe invert; also the outlet elevation for selective withdrawal. |
| `coefficient` | number | see below | 0 (type default) | > 0 to override | weir, orifice, pipe | Discharge coefficient; 0 or less selects 1.84 (weir, SI form), 0.62 (orifice) or 0.80 (pipe). |
| `width_m` | number | m | 0 | > 0 for a weir | weir | Crest length. |
| `area_m2` | number | m² | 0 | > 0 for orifice and pipe | orifice, pipe | Flow area. |
| `opening` | number | – | 1 | 0 to 1 | orifice, pipe | Gate opening fraction; the rating multiplies the area by it. |
| `tailwater_elevation_m` | number | m | −10³⁰ (free outfall) | finite | weir, orifice, pipe | Downstream water level. |
| `capacity_m3_s` | number | m³/s | 0 | ≠ 0 for a pump | pump | Pump rate: positive pumps water **into** the column, negative pumps it out. |
| `scheduled_discharge_m3_s` | number | m³/s | absent | ≥ 0 | all | Requested release. Its presence makes the structure scheduled: the release is the smaller of the rating and this magnitude. |
| `start_elevation_m`, `stop_elevation_m` | number | m | absent | stop ≤ start; both or neither | all | Level control with a deadband. |
| `placement` | string | | `selective-withdrawal` | an outflow placement (2.5.1) | all | Vertical placement of the released water. A pump with positive capacity uses `density-matched` instead of `selective-withdrawal`. |
| `outlet_width_m` | number | m | 0 | ≥ 0 | all | Outlet width for selective withdrawal. |
| `temperature_c` | number | °C | | finite | pump with positive capacity | Temperature of the pumped inflow. A structure's schedule cannot set it. |
| `concentrations` | object | species units | 0 | ≥ 0, transported | pump with positive capacity | Composition of the pumped inflow. |
| `schedule` | array | | | | | Controls: `opening` (0 to 1), `tailwater_elevation_m`, `scheduled_discharge_m3_s` (≥ 0). |

Ratings, with upstream water surface \f$ \eta \f$ (m) in the structure's column, crest
\f$ z_c \f$, tailwater \f$ z_t \f$, head \f$ H = \eta - z_c \f$, coefficient *C*, gravity
the solver's gravity *g* (9.80665 m/s² by default) and opening *o*; every rating is zero when \f$ H \le 0 \f$, except a pump's:

| Type | Discharge (m³/s) |
|---|---|
| weir | \f$ Q = C\,L\,H^{3/2} \f$; with tailwater above the crest, \f$ Q \left(1 - (H_t/H)^{3/2}\right)^{0.385} \f$ with \f$ H_t = z_t - z_c \f$ (Villemonte), and 0 once \f$ H_t \ge H \f$ |
| orifice | \f$ Q = C\,A\,o\,\sqrt{2 g \Delta h} \f$, with \f$ \Delta h = H \f$ for a free outfall and \f$ \eta - z_t \f$ once the tailwater is above the center |
| pipe | \f$ Q = C\,A\,o\,\sqrt{2 g (\eta - \max(z_t, z_c))} \f$ (runs full) |
| pump | \f$ \vert \mathrm{capacity} \vert \f$, independent of head and opening; a pump that withdraws takes no more than its column holds above the dry depth over each substep, so it runs dry instead of emptying the column |

Remarks:
- Weirs, orifices, pipes and pumps with negative capacity release water from their column; a pump
  with positive capacity adds water to it. Released water leaves the model (there is no downstream
  column); to move water between columns use an internal transfer.
- **Level control.** A structure with start and stop elevations starts off. It switches on when the
  upstream surface reaches the start elevation and off when it falls to the stop elevation, and holds
  its state in between. Control works for any type.
- **Requested release.** `scheduled_discharge_m3_s` (static or scheduled) caps the rated release:
  the operator opens the structure as far as the request needs and no further, and cannot exceed
  what the head passes. An outlet group sets this request on its ports every step.
- The static `opening` is not range-checked; the rating clamps it to [0, 1]. Scheduled openings
  outside [0, 1] are refused.
- **Placement must describe an outflow** for every structure except a positive-capacity pump. A
  release structure with `"placement": "density-matched"` is refused when the operations are
  configured: `structure '<id>' releases water, so it cannot use "density-matched" placement; …`.
- Structures are reported in `budget_<family>_structure_in` (positive pumps) and
  `budget_<family>_structure_out`.

Example:
The `ops-structures` example gives a stratified 200 m × 100 m × 10 m basin a weir, a gate with a
scheduled opening, a culvert with a requested release, two group ports, a level-controlled drain pump
and a return pump into column 0:

@verbinclude ops-structures/case.json

```text
30,budget_water_structure_in,0,3
30,budget_water_structure_out,0,137.16942272594895
60,budget_water_structure_in,0,6.0000000000000018
60,budget_water_structure_out,0,271.90684303385683
120,water_volume,0,199396.54633691401
120,budget_water_residual,0,-5.8207660913467407e-11
120,budget_water_structure_in,0,12.000000000000002
120,budget_water_structure_out,0,615.45366308594635
120,budget_heat_structure_in,0,703248000
```

The return pump adds 0.1 m³/s × 120 s = 12 m³ at 14 °C, which is 12 × 14 × 4.186 × 10⁶ =
7.03248 × 10⁸ J. The water budget closes: 200,000 + 12 − 615.4537 = 199,396.5463 m³.

Messages:
`unknown structure type`; `structure column index must be non-negative`;
`a weir needs a positive crest length`; `an orifice or pipe needs a positive flow area`;
`a pump needs a non-zero capacity`; `pump '<id>' adds water, so it needs temperature_c`;
`a structure's start and stop elevations must be given together`;
`the stop elevation must not exceed the start elevation, or the deadband is inverted and the structure would chatter`;
`outlet width must be nonnegative`; `opening must be in [0,1]` (static or scheduled);
`scheduled magnitude/concentration must be nonnegative`; and at run time
`gate opening must lie in [0, 1]`,
`a scheduled release is a magnitude and cannot be negative; direction is a property of the structure, not the schedule`,
`structure '<id>' references a column that does not exist in this mesh`.

### 2.5.4 Section: `outlet_groups` {#fvq_engine_ch2_outlet_groups}

Purpose:
Shares one release demand among several structure ports and, when blending, chooses the pair of ports
whose mixed release is closest to a target temperature. This is multi-port selective withdrawal
operation.

Format:
```json
"outlet_groups": {
  "schema": "fvqual.operations/1.0",
  "section": "outlet_groups",
  "value": [
    {"id": "release", "ports": ["upper", "lower"], "demand_m3_s": 0.6,
     "target_temperature_c": 15, "blend": true,
     "schedule": [{"time_s": 0, "demand_m3_s": 0.6, "target_temperature_c": 15},
                  {"time_s": 3600, "demand_m3_s": 0.3, "target_temperature_c": 20}]}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `id` | string | | | unique across all operations | yes | Group name. |
| `ports` | array of strings | | | nonempty; IDs of structures in `structures`; no repeats | yes | The ports the group controls. A structure may belong to one group only. |
| `demand_m3_s` | number | m³/s | 0 | ≥ 0 | no | Total release requested. |
| `target_temperature_c` | number | °C | 0 | finite | no | Release temperature sought when blending. |
| `blend` | boolean | | `true` | | no | Seek the target temperature; `false` shares the demand by capacity. |
| `schedule` | array | | | | no | Controls: `demand_m3_s`, `target_temperature_c`. |

Remarks:
- Every step, for each port the group computes its capacity (the port's rating at the current
  surface) and the temperature it would deliver if it alone passed the whole demand (the
  withdrawal-zone mean at that discharge).
- With `blend` false, each port is asked for demand × its capacity / total capacity.
- With `blend` true, the group takes the warmest port no colder than the target and the coldest port
  no warmer than it (ports with zero capacity are skipped) and splits the demand by heat balance,
  \f$ f = (T^* - T_\mathrm{cold}) / (T_\mathrm{warm} - T_\mathrm{cold}) \f$ to the warm port and
  1 − *f* to the cold one. When no pair brackets the target, the single port closest to it is asked
  for the whole demand, and the release temperature misses the target.
- Each request is then capped at the port's capacity. A shortfall is not moved to other ports.
- The group overwrites its ports' `scheduled_discharge_m3_s` every step, and a demand of 0 shuts
  every port. Blending needs the temperature species, which a component always registers.
- With `blend` true and no `target_temperature_c` the target is 0 °C, which selects the coldest
  port. State the target.

Example:
The `ops-structures` example above: ports `upper` (−2 m) and `lower` (−8 m) blend toward 15 °C for a
minute, then toward 20 °C at half the demand.

Messages:
`outlet group needs named structure ports`; `unknown outlet port: <id>`;
`a port may belong to only one group`; `temperature blending requires temperature`;
`an outlet group needs at least one port`;
`outlet group '<id>' references a structure that does not exist`;
`outlet group '<id>' lists the same port twice`;
`an outlet group's demand is a magnitude and cannot be negative`.

### 2.5.5 Section: `internal_transfers` {#fvq_engine_ch2_transfers}

Purpose:
Moves water from one column to another inside the model — a pumped storage line, a bypass, a
skimmer — together with exactly the heat and constituents the intake withdrew.

Format:
```json
"internal_transfers": {
  "schema": "fvqual.operations/1.0",
  "section": "internal_transfers",
  "value": [
    {"id": "pumpline", "from_column": 2, "to_column": 0, "discharge_m3_s": 0.1,
     "from_placement": "selective-withdrawal", "from_elevation_m": -4, "width_m": 0,
     "to_placement": "density-matched"}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
|---|---|---|---|---|---|---|
| `id` | string | | | unique across all operations | yes | Transfer name. |
| `from_column`, `to_column` | integer | index | | 0 to faces − 1, different | yes | Intake and outfall columns. |
| `discharge_m3_s` | number | m³/s | 0 | ≥ 0 | no | Rate moved; reverse the columns to reverse the direction. |
| `from_placement` | string | | `selective-withdrawal` | any except `density-matched` | no | Intake placement. |
| `to_placement` | string | | `density-matched` | any except `selective-withdrawal` | no | Outfall placement. |
| `from_elevation_m`, `to_elevation_m` | number | m | 0 | finite | no | Intake and outfall elevations, for `elevation` and `selective-withdrawal`. |
| `width_m` | number | m | 0 | ≥ 0 | no | Intake width for selective withdrawal. |
| `schedule` | array | | | | no | Control: `discharge_m3_s` (≥ 0). |

Remarks:
- The intake and the outfall are written together, equal and opposite, so a transfer never adds or
  removes water. The outfall delivers the flux-weighted mean temperature and concentration of the
  cells the intake drew from, through the same weights, so heat and mass are moved exactly.
- A transfer has no `temperature_c` or `concentrations`: its composition is what it withdraws. The
  intake's withdrawal angle is π.
- Transfers are reported in `budget_<family>_transfer_in` and `budget_<family>_transfer_out`, which
  are equal at every time.

Example:
The `ops-transfers` example runs a selective-withdrawal pump line from column 2 to column 0, doubled
after a minute, and a surface skimmer from column 0 to the bed of column 2:

@verbinclude ops-transfers/case.json

```text
60,water_volume,0,90000.000000000015
60,budget_water_transfer_in,0,9
60,budget_water_transfer_out,0,9
60,budget_heat_transfer_in,0,652989800.41550827
60,budget_heat_transfer_out,0,652989800.41550827
120,water_volume,0,90000
120,budget_water_transfer_in,0,24
120,budget_water_transfer_out,0,24
120,budget_heat_transfer_in,0,1682596352.1514709
120,budget_heat_transfer_out,0,1682596352.1514709
```

(0.1 + 0.05) × 60 = 9 m³ by 60 s and 9 + (0.2 + 0.05) × 60 = 24 m³ by 120 s; the volume does not
change.

Messages:
`internal transfer must connect different columns`; `invalid transfer placement or width`;
`transfer column indices must be non-negative`;
`transfer '<id>' moves water from a column to itself, which does nothing but cycle it through the intake`;
`a transfer rate is a magnitude; reverse the columns to reverse the direction`.

### 2.5.6 Accounting for operations {#fvq_engine_ch2_operations_budget}

Every water exchange is assigned to one origin: `source` (2.5.2), `structure` (2.5.3, including
groups), `boundary` (@ref fvq_engine_ch2_ob), `coupled` (recorded and live inflows,
@ref fvq_engine_ch2_inflows) or `transfer` (2.5.5). For each origin and for water, heat and every
species the component publishes cumulative `budget_<family>_<origin>_in` and
`budget_<family>_<origin>_out` items, positive magnitudes since the start of the run, alongside
`budget_water_initial` and `budget_water_residual` (the current volume less the initial volume and the
net of all origins). Their definitions and units are in Chapter 4 (@ref fvq_engine_ch4_budgets).

## 2.6 Reaction Deck {#fvq_engine_ch2_reaction_deck}

A reaction deck is a text file that declares water-quality species, named constants, rate laws,
settling and light attenuation. The engine reads the network as data: adding a constituent or changing
a rate law needs no rebuild. The deck reaches the component through one of two arguments —
`kinetics_file` (a file) or `reaction_deck` (the text inline) — never both. `reaction_constants`
overrides deck constants without editing the deck. The parser is `ReactionFile::parse`
([src/kinetics/reactionfile.cpp](../../../../src/kinetics/reactionfile.cpp)); rate laws are compiled
by `ReactionNetwork::compile` ([src/kinetics/reactionnetwork.cpp](../../../../src/kinetics/reactionnetwork.cpp))
and parsed by the expression language of
[src/kinetics/expression.cpp](../../../../src/kinetics/expression.cpp). The kinetic formulation —
splitting from transport, the adaptive integrator, scopes, settling and light — is in
@ref fvq_reactions.

### 2.6.1 Argument: `kinetics_file` {#fvq_engine_deck_kinetics_file}

Purpose:
Names a reaction deck file. The deck is read and parsed when the component initializes, so a
malformed deck stops the run with its file and line before anything is built.

Format:
```json
"kinetics_file": {"@uri": "oxygen.rxn"}
"kinetics_file": {"values": ["oxygen.rxn"]}
```

Parameters:

| Item | Type | Default | Required | Meaning |
|---|---|---|---|---|
| reference | path or URL | empty (no deck) | no | Deck file. |

Remarks:
- Use the `@uri` form: the composition loader resolves its relative path against the composition's
  folder. A path given in the `values` form is used as written, which `fvqual run` resolves against
  the process's working directory: `{"values": ["deck.rxn"]}` run from another folder fails with
  `Cannot open file: deck.rxn`.
- The file filter `Reaction Decks (*.rxn)` is advisory; any extension is read.
- Messages from the deck name the resolved path, for example
  `/…/oxygen.rxn:12: unknown section 'RATE'`.
- With `kinetics_file` and a nonempty `reaction_deck` both given, the run stops with
  `choose an inline reaction deck or kinetics_file, not both`.

Messages:
`kinetics_file requires one reaction-deck reference`; `Cannot open file: <path>`;
`choose an inline reaction deck or kinetics_file, not both`; and the deck messages below.

### 2.6.2 Argument: `reaction_deck` {#fvq_engine_deck_inline}

Purpose:
Carries the deck text inside the composition, in the operations envelope (@ref fvq_forcinginput).

Format:
```json
"reaction_deck": {
  "schema": "fvqual.operations/1.0",
  "section": "reaction_deck",
  "value": "[SPECIES]\nA kg/m3 0.002\n[RATES]\nA WATER 0 - 1/86400 * A\n"
}
```

Remarks:
- `value` must be a JSON string; lines are separated by `\n`. An empty string means no deck.
- Messages from an inline deck name `reaction_deck` as the file: `reaction_deck:3: …`.

### 2.6.3 Deck grammar {#fvq_engine_ch2_deck_grammar}

The deck is line oriented. On every line the text from the first `;` onward is a comment — also
inside an expression — and the rest is trimmed. Blank lines are skipped. A line that starts with `[`
is a section header and must end with `]`; the name inside is trimmed and compared in upper case, so
`[rates]` and `[ Rates ]` both open `[RATES]`. Every data line must follow a header. Sections may
appear in any order and more than once; their rows add up. Fields are separated by spaces or tabs and
may not contain spaces, except the rate expression, which is the rest of its line.

Numeric fields — initial values, constants, settling velocities and attenuations — accept a number or
a variable-free expression in the language of @ref fvq_engine_ch2_deck_expressions, written as one
token without spaces: `0.3/86400`, `2^-1`, `1/24*86400`.

#### Record: `[SPECIES]`

Format: `id units initial [BENTHIC]`

| Field | Type | Meaning |
|---|---|---|
| `id` | name | Species identifier. Must be unique, and is used by rate laws, `concentrations` objects and outputs. |
| `units` | text | Concentration units. `kg/m3`, `mg/L`, `g/m3`, `ug/L` and `mg/m3` are converted to kg in inventories and budgets; `kg/m2` and `g/m2` are converted for budgets; any other text is kept as a label, and the species' outputs and budgets are marked `dimensions undeclared` in their own basis (units × m³ or × m²). |
| `initial` | number | Initial value everywhere. |
| `BENTHIC` | keyword | Optional, any case. Makes the species a bed store: areal (mass per m² of the column's bed interface, its plan area on a prismatic column), not transported, held in each column's bottom cell. A concentration unit (`kg/m3`, `mg/L`, `g/m3`, `ug/L`, `mg/m3`) is refused. |

Remarks:
- A species ID must contain only letters, digits, `_` and `-`, must not start with `__hc_`,
  `inventory_`, `accepted_` or `budget_`, and must not equal an output name (`temperature`, `eta`,
  `water_depth`, `velocity_x`, `velocity_y`, `cell_volume`, `water_volume`, `heat_inventory`,
  `accepted_water`, `accepted_heat`). A name with `-` is accepted, and may be a law's target, but a
  rate law that writes it is refused, because `-` there is subtraction:
  `rate law for '<id>' writes species '<species>', but '-' in a rate law is subtraction; rename the species (for example '<species with _>')`.
- Deck species are registered after temperature and before `recorded_inflows` and
  `conservative_species` species; an ID may be declared once across all of them.

Messages:
`a species needs an id, units and initial value`; `a species takes at most four fields`;
`'<token>' is not a species qualifier; expected BENTHIC`;
`benthic species '<id>' is mass per unit area, but '<units>' is a concentration; use an areal unit such as g/m2 or kg/m2`;
`species '<id>' is declared twice`;
`species '<id>' is already registered`;
`species identifier is unsafe or collides with a reservoir output: <id>`.

#### Record: `[CONSTANTS]`

Format: `name value`

| Field | Type | Meaning |
|---|---|---|
| `name` | name | Constant identifier for rate laws. Unique; may not equal a species ID. |
| `value` | number | Value in the units the rate laws need. Time is seconds: write a per-day rate as `k/86400`. |

Messages:
`a constant needs a name and a value, with no spaces inside the value`;
`constant '<name>' is already defined`; `constant '<name>' collides with a species of the same name`.

#### Record: `[RATES]`

Format: `species scope expression`

| Field | Type | Meaning |
|---|---|---|
| `species` | species ID | The species whose rate of change this law gives. |
| `scope` | `WATER`, `SURFACE`, `BED` (any case) | Where the law acts (see below). Required: an omitted scope would make `DO 0 - k*BOD` ambiguous. |
| `expression` | expression | The rest of the line. Must be a well-formed expression (@ref fvq_engine_ch2_deck_expressions) whose names all resolve (@ref fvq_engine_ch2_deck_variables). |

Scopes and units, for a water-column species with concentration *C*:

| Scope | Acts in | Units of the expression | Converted to a concentration rate by |
|---|---|---|---|
| `WATER` | every cell | *C* per second | nothing |
| `SURFACE` | the top cell of each column | *C* · m per second (mass per m² per second) | × interface area / cell volume (÷ thickness for a prism) |
| `BED` | the bottom cell of each column | *C* · m per second | × bed area / cell volume |

Remarks:
- A species may have one law per scope; laws in different scopes add into one rate. A one-layer
  column is both surface and bed.
- A `BENTHIC` species' laws act only in the bottom cell and are already areal: they are not divided
  by thickness. A benthic species may not have a `SURFACE` law.
- Whether a network conserves mass is the author's choice: `A WATER 0 - k*A` with `B WATER k*A`
  conserves, a decay alone does not. The `budget_<id>_reaction` items report what the reactions did
  (Chapter 4).

Messages:
`a rate law needs a species, a scope and an expression`;
`'<scope>' is not a scope; expected WATER, SURFACE or BED`; `rate law for '<id>' is empty`;
`rate law for '<id>' is not a valid expression: <text>`;
`species '<id>' already has a rate law in this scope`;
`rate law refers to species '<id>', which is not registered`;
`rate law for '<id>' refers to <n> name(s) that are neither a species, a derived field, nor a constant: <text>`;
`a benthic inventory rate cannot be surface-scoped`;
`species '<name>' collides with a reserved derived-field name`.
Compilation messages are prefixed `compiling kinetics: `; settling and light messages
`configuring kinetics: `.

#### Record: `[SETTLING]`

Format: `species velocity [receiver]`

| Field | Type | Units | Meaning |
|---|---|---|---|
| `species` | species ID | | A transported species that settles. |
| `velocity` | number | m/s, ≥ 0 | Downward settling velocity. Write `2/86400` for 2 m/day. |
| `receiver` | species ID | | Optional `BENTHIC` species that collects what settles out of the bottom cell. Without one, settled material leaves the model. |

Messages:
`a settling entry needs a species and a velocity, and optionally a benthic receiver`;
`settling refers to species '<id>', which is not registered`;
`settling refers to benthic species '<id>', which is not registered`;
`settling velocity must be non-negative; buoyant rise is not modeled here`;
`species '<id>' is benthic and already on the bed; it cannot settle`;
`'<id>' is transported, so material settled into it would be advected away again; a benthic receiver must be a bed species (BENTHIC in a deck)`.

#### Record: `[LIGHT]`

Format: `species attenuation`

| Field | Type | Units | Meaning |
|---|---|---|---|
| `species` | species ID | | A species that shades. |
| `attenuation` | number | m²/g (per concentration unit), ≥ 0 | Specific attenuation: concentration × attenuation adds to the extinction coefficient (1/m) of the light field rate laws read. |

Remarks:
- The coefficient shades the kinetic light field `__LIGHT__`
  (@ref fvq_engine_ch2_deck_variables). It does not change the penetration of shortwave in the heat
  budget, which uses `solar_attenuation_m_inv` of `meteorology`.

Messages:
`a light entry needs a species and an attenuation`;
`light attenuation refers to species '<id>', which is not registered`;
`specific attenuation must be non-negative`.

Messages common to all sections:
`section header '<text>' is not closed`; `unknown section '<NAME>'`;
`content before any section header`; `'<text>' is not a number or arithmetic expression`;
`'<text>' refers to '<name>', but a numeric field cannot use variables`. Each is printed as
`<file>:<line>: <message>`.

### 2.6.4 Expression language {#fvq_engine_ch2_deck_expressions}

Rate laws and numeric fields use one expression language, shared in lineage with the OpenSWMM
engine's math expressions. An expression is tokenized, converted to postfix by the shunting-yard
algorithm and checked to leave exactly one value when evaluated.

Tokens:

| Token | Form |
|---|---|
| Number | Digits and `.`, with an optional exponent `e` or `E` and sign: `0.5`, `.5`, `3e-6`. A leading sign is the unary minus operator. |
| Name | A letter or `_`, then letters, digits and `_`. A name that is a function (any case) is the function; any other name is a variable. |
| Operators | `+`, `-`, `*`, `/`, `^`, `(`, `)`, `,` |
| Anything else | Refused: `5%` and `$x` are not valid expressions. |

Precedence, from loosest to tightest:

| Level | Operators | Associativity |
|---|---|---|
| 1 | `+`, `-` (binary) | left |
| 2 | `*`, `/` | left |
| 3 | `^` | right: `2^3^2` = 2⁹ = 512 |
| 4 | unary `-` (at the start, after an operator, `(` or `,`) | right |

Unary minus binds tighter than `^`: `-2^2` is (−2)² = 4, and `-x^2` is x², not −x². Write
`0 - x^2` for the negative. `2^-1` is 0.5.

Functions (one argument unless stated):

| Function | Value | Guard |
|---|---|---|
| `abs(x)` | \f$ \vert x \vert \f$ | |
| `sgn(x)` | 1, 0 or −1 by the sign of *x* | |
| `step(x)` | 1 if *x* ≥ 0, else 0 | |
| `sqrt(x)` | \f$ \sqrt{x} \f$ | 0 for *x* < 0 |
| `exp(x)` | \f$ e^x \f$ | |
| `log(x)` | natural logarithm | 0 for *x* ≤ 0 |
| `log10(x)` | base-10 logarithm | 0 for *x* ≤ 0 |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan` | trigonometric, radians | |
| `cot(x)` | 1 / tan *x* | 0 where tan *x* = 0 |
| `sinh`, `cosh`, `tanh` | hyperbolic | |
| `coth(x)` | 1 / tanh *x* | 0 where tanh *x* = 0 |
| `acot(x)` | atan(1/*x*) | ±π/2 at *x* = 0 |
| `min(a, b)`, `max(a, b)` | smaller, larger of two | two arguments only |

Other guards: division by zero gives 0; `^` is `pow`, so a negative base with a fractional exponent
gives NaN.

Remarks:
- Numeric fields and rate laws evaluate every function in the table the same way. Rate laws run on a
  fast evaluator with a fixed stack of 32 intermediate values; a law nested deeper (for example 33
  nested `1+( … )` terms) is evaluated by the general evaluator instead, with the same result.
- A malformed expression (`2 +`, `* 3`, empty, unbalanced parentheses, a character outside the
  language such as `%` or `$`, or a number that does not read whole such as `1..2`) is refused when
  the deck is read (numeric fields) or when the rate is added (rate laws).
- A rate law that becomes NaN or infinite in a cell (for example a negative base with a fractional
  exponent), or a network too stiff to integrate within the step limit, fails the step:
  `reaction integration failed in <n> of <m> cells (first: cell <c>): …`. The `msg-update-failure`
  case runs a decay of 10⁶ 1/s:

@verbinclude msg-update-failure/stiff.rxn

```text
fvqual run case.json
exit 1
workflow error: component 'basin' failed during update
error [basin]: advancing the solver: reaction integration failed in 4 of 4 cells (first: cell 0): the adaptive integrator did not reach the tolerance within its step limit; the network may be too stiff for the time step
```

Messages:
`rate law for '<id>' is not a valid expression: <text>`; `'<text>' is not a number or arithmetic expression`.

### 2.6.5 Variables a rate law may use {#fvq_engine_ch2_deck_variables}

A variable in a rate law must be one of these, matched without regard to case:

| Name | Value |
|---|---|
| A species ID | The species' current value in the cell: every deck species, every `conservative_species` and `recorded_inflows` species, and temperature as `__TEMPERATURE__` (°C). |
| A constant name | The constant's value (after `reaction_constants`). |
| `__DEPTH__` | Depth of the cell center below the free surface (m). |
| `__THICKNESS__` | Cell thickness (m). |
| `__LIGHT__` | Layer-mean irradiance of the kinetic light field (W/m²). |

Remarks:
- An unresolved name stops the run when the network is compiled, naming the law
  (@ref fvq_engine_ch2_deck_examples, `deck-unbound`).
- Names that differ only in case (a constant `k` and a species `K`, or species `Dye` and `dye`) are
  refused when the network is compiled, since either would bind every reference to the other.
- **`__LIGHT__` follows the meteorology.** With a `met_air_temperature` series or a `meteorology`
  section, the kinetic light field is lit by the same net shortwave as the heat budget. A deck that
  uses `__LIGHT__` without either is refused while the composition loads (the `msg-light-dark`
  case): `a rate law uses __LIGHT__, but no shortwave reaches the light field; give met_air_temperature or a meteorology section`.
- `__AGE__` (the water-age species of the C++ template) is not registered by a deck; declare an
  ordinary species for age, as in @ref fvq_engine_ch2_deck_templates.

### 2.6.6 Argument: `reaction_constants` {#fvq_engine_deck_constants}

Purpose:
Overrides deck constants by name, for calibration and sensitivity runs, without editing the deck. The
overridable constants are also the differentiable arguments when `conditional_species_derivatives` is
1 (@ref fvq_engine_ch5_derivatives).

Format:
```json
"reaction_constants": {"kd": 4.0509259259e-6, "theta": 1.05}
```

Parameters:

| Item | Type | Units | Required | Meaning |
|---|---|---|---|---|
| key | constant name | | | Must be a constant declared in the deck's `[CONSTANTS]`. |
| value | number | the constant's own (seconds for time) | | Finite replacement value. |

Remarks:
- Names not in the deck, and nonfinite values, stop the run with
  `reaction_constants names must exist in the deck and values must be finite`. Constants not named
  keep their deck values.
- When the component prepares, the argument's identifiers become the full list of deck constants,
  in deck order, holding the overridden or deck values; they are reapplied at every step. A host
  that edits a value between steps changes the constant from the next step; a host that changes the
  set of identifiers must reinitialize the component.

Messages:
`reaction_constants names must exist in the deck and values must be finite`;
`reaction_constants identifiers changed; reinitialize the component`;
`reaction constant must be finite`; `reaction constant must exist and have a finite value`.

### 2.6.7 Templates written as decks {#fvq_engine_ch2_deck_templates}

The C++ library has three model builders in
[src/kinetics/templates.cpp](../../../../src/kinetics/templates.cpp): `WaterAgeTemplate`,
`FirstOrderDecayTemplate` and `DissolvedOxygenTemplate`. They install ordinary rate laws, constants
and settling through the same network a deck configures, with parameters given per day and converted
to seconds. A composition cannot select a template by name; write its rate laws as a deck. The test
`ReactionFile.AFileAndATemplateProduceTheSameModel`
([tests/test_reactionfile.cpp](../../../../tests/test_reactionfile.cpp)) requires a decay deck and the
decay template to agree to round-off.

| Template | Species | Rate laws installed (deck form) |
|---|---|---|
| Water age | `__AGE__` (d) | `__AGE__ WATER 1 / 86400` and `__AGE__ SURFACE 0 - r * __AGE__ * __THICKNESS__`, r = 1/(contact time × 86400) s⁻¹, contact time 1/24 d by default |
| First-order decay | `id` (`TRACER`, g/m3), optional benthic receiver (g/m2) | `id WATER 0 - k * theta ^ (__TEMPERATURE__ - 20) * id`, k = rate per day / 86400 (no law when the rate is 0; no `theta` term when θ = 1, default 1.047); optional settling velocity per day / 86400 |
| Dissolved oxygen | `DO`, `CBOD`, and optionally `NH4`, `NO3`, `PO4`, `ALGAE` (g/m3) | CBOD oxidation, nitrification (4.57 g O₂/g N), algal growth limited by `__LIGHT__` and nutrients, respiration and mortality, surface reaeration `kL (saturation − DO)`, a bed oxygen demand, algal settling and self-shading |

Written as a deck and run with `fvqual run`, the algal growth term of the dissolved-oxygen template
needs meteorology to light it (`__LIGHT__`, Section 2.6.5).

Example:
The `deck-template` example writes the first-order decay template (coliform decay, k₂₀ = 0.8/day,
θ = 1.07) and the water-age template (contact time 1 hour) as an inline deck, at 25 °C:

@verbinclude deck-template/case.json

```text
7200,COLI,0,91.073487655729068
7200,COLI,1,91.07348765572894
7200,COLI,2,91.073487655728883
7200,AGE,0,0.057452932492097278
7200,AGE,1,0.063330440686963849
7200,AGE,2,0.063844247699771831
```

The decay matches \f$ 100\,\exp(-0.8/86400 \times 1.07^{5} \times 7200) = 91.0734876557 \f$. Age grows
at one day per day (7200 s = 0.0833 d) and is held back most in the surface layer.

### 2.6.8 Examples {#fvq_engine_ch2_deck_examples}

The `deck-expression` example is a dissolved-oxygen deck read with `kinetics_file`, with one constant
overridden by `reaction_constants`:

@verbinclude deck-expression/oxygen.rxn

@verbinclude deck-expression/case.json

After one hour at 20 °C (`geometry_values` sets the initial temperature), the run records:

```text
3600,inventory_DO,0,325.55436527903294
3600,inventory_BOD,0,118.26269861236661
3600,budget_BOD_reaction,0,-1.7373013876332115
3600,budget_DO_reaction,0,5.5543652790335472
3600,budget_SS_settling,0,-4.1319172040165872
3600,budget_SSBED_settling,0,4.1319172040167862
3600,BOD,0,2.9565674653091847
3600,SSBED,2,0.41319198441609428
```

The BOD concentration checks against the override, 0.35/day:
\f$ 3.0\,\exp(-0.35/24) = 2.95657 \f$; the deck value 0.3/day would give 2.96273. What settles out of
`SS` (−4.132 kg) arrives in `SSBED` (+4.132 kg), whose areal value appears only in each column's
bottom cell (index 2 of column 0). `DO` gains mass because reaeration toward 9 g/m³ outweighs the
BOD and bed demands.

The `deck-unbound` example shows the binding check. `BODD` is a typo for `BOD`:

@verbinclude deck-unbound/typo.rxn

```text
fvqual run case.json
exit 1
composition failed: Component "reservoir" failed to reach Initialized after initialize()
  - Argument initialization failed: compiling kinetics: rate law for 'DO' refers to 1 name(s) that are neither a species, a derived field, nor a constant: 0 - kd * BODD
```

## 2.7 Recorded and Live Inflows {#fvq_engine_ch2_inflows}

Inflows from another model (typically the outfalls of a SWMM drainage model) reach FVQual as
integrated amounts per interval: a volume of water, the heat it carries and the mass of each
species, delivered over a stated interval to stated columns. Two inputs carry them:

| Input | Source of the intervals | Use it when |
| --- | --- | --- |
| `recorded_inflows` argument | a JSON series file, `fvqual.inflow-series/1.0` | replaying a donor's recorded exports, or any standalone run with known inflow volumes |
| `integrated_inflows` input | one JSON packet per interval, `hydrocouple.integrated-inflow/1.0`, from a live donor component | running FVQual coupled to the donor in one composition |

Both deliver through the same receiver (`Coupling::IntervalTransferReceiver`,
[src/coupling/intervaltransfer.cpp](../../../../src/coupling/intervaltransfer.cpp)), so a recorded
replay of a live run's packets reproduces its state exactly (test
`LiveInflows.NonuniformFramesConserveAndExactlyMatchRecordedReplay` in
[tests/test_liveinflows.cpp](../../../../tests/test_liveinflows.cpp)). A component uses one or the
other: with both, validation fails with
`Choose live integrated inflows or recorded inflows, not both`. Application Chapter 3
(@ref fvq_application_ch3_coupled_inflows) works through a coupled SWMM case.

Open boundaries and column sources (2.4, 2.5) are the other ways to bring water in; they are
specified as rates in the composition, not as donor intervals.

### 2.7.1 Argument: `recorded_inflows` {#fvq_engine_arg_recorded_inflows}

Purpose:
Names a recorded series of inflow intervals for the run to consume, one interval per update.

Format:
```json
"recorded_inflows": {"@uri": "inflow_series.json"}
"recorded_inflows": {"values": ["inflow_series.json"]}
```

Parameters:

| Name | Type | Default | Required | Meaning |
| --- | --- | --- | --- | --- |
| reference | local path or `file:` URI | none | no | The series file (2.7.2). An empty string means no series. |

Remarks:
- The file is read and checked when the payload is applied, and again when the component
  initializes. Errors in the file therefore appear with the argument named:
  `composition failed: Component "<id>", argument "recorded_inflows": <message>`.
- Use `@uri`, which the SDK resolves against the composition's directory. A path in the `values`
  form is used as written, relative to the working directory (2.1.5).
- Only local files are read; any URI scheme other than `file:` is refused.
- The run is driven by the series: each update applies the next interval and advances the model by
  that interval's length, whatever `coupling_interval_s` says (it still has to be positive and no
  longer than the duration). The run records one step per interval. Inside an interval the solver
  takes internal steps no longer than `maximum_time_step_s`.
- The last interval must end at `duration_s` (within 10⁻⁸ s), and every column index must be a
  column of the mesh.
- The argument writes itself back to a composition as `{"@uri": ...}`.

Example:
The `inflow-recorded` case delivers three intervals to a two-column basin at 10 °C: warm water at
the surface of column 0, cold water at the bed of column 1, then an interval with no inflow.

@verbinclude inflow-recorded/case.json

@verbinclude inflow-recorded/inflow_series.json

The run takes one step per interval and records the cumulative accepted totals and the coupled
budget term (extract of `output/results.csv`):

```text
fvqual run case.json
completed 3 steps; manifest at ./output/run.json

30,water_volume,0,50000.5
30,accepted_water,0,0.5
30,accepted_heat,0,41860000
30,accepted_tracer,0,0.01
30,budget_water_coupled_in,0,0.5
45,water_volume,0,50000.75
45,accepted_water,0,0.75
45,accepted_heat,0,46046000
45,budget_water_coupled_in,0,0.75
60,water_volume,0,50000.75
60,inventory_tracer,0,0.010000000000000004
```

The first interval's 41,860,000 J in 0.5 m³ is water at 41,860,000 / (0.5 × 1000 × 4186) = 20 °C;
the second's 4,186,000 J in 0.25 m³ is 4 °C.

Messages: the file messages of 2.7.2 (payload); `inflow argument needs exactly one file reference`,
`recorded inflows require a local file reference`, `Cannot open file: <path>` (payload);
`inflow series horizon must equal the configured end time`,
`inflow column is outside the configured mesh` (initialization); the delivery messages of 2.7.3
(step). The `msg-inflow-horizon` case ends its series at 30 s in a 60 s run:

@verbinclude msg-inflow-horizon/inflow_series.json

```text
fvqual run case.json
exit 1
composition failed: Component "basin" failed to reach Initialized after initialize()
  - Argument initialization failed: inflow series horizon must equal the configured end time
```

### 2.7.2 File: inflow series (`fvqual.inflow-series/1.0`) {#fvq_engine_ch2_inflow_series}

Purpose:
Holds the integrated amounts a donor exported, interval by interval, in the units FVQual receives
them in.

Format:
```json
{
  "schema": "fvqual.inflow-series/1.0",
  "units": {"time": "elapsed_s", "water": "m3",
            "heat": "J_relative_to_0_degC", "species": "kg"},
  "species": {"<id>": {"units": "kg/m3", "initial": 0}},
  "frames": [
    {"id": "<interval id>", "start_s": 0, "end_s": 30,
     "inflows": [
       {"column": 0, "volume_m3": 0.5, "heat_j": 41860000,
        "placement": "surface", "elevation_m": 0,
        "species_mass_kg": {"<id>": 0.01}}
     ]}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `schema` | string | | | `fvqual.inflow-series/1.0` | yes | Format identifier. |
| `units` | object | | | exactly the four pairs shown | yes | Declares the units; any other object is refused. |
| `species` | object | | {} | | no | Species the series brings, registered by the receiver. |
| `species.<id>.units` | string | | | `kg/m3` | yes, per species | Concentration units of the registered species. |
| `species.<id>.initial` | number | kg/m³ | 0 | ≥ 0 | no | Initial concentration in the basin. |
| `frames` | array | | | at least one | yes | The intervals, in time order. |
| `frames[].id` | string | | | non-empty, unique in the file | yes | Interval identifier; becomes the receipt id. |
| `frames[].start_s` | number | s | | 0 for the first; the previous `end_s` after that | yes | Interval start, elapsed time. |
| `frames[].end_s` | number | s | | > `start_s`; the last equals `duration_s` | yes | Interval end, elapsed time. |
| `frames[].inflows` | array | | | may be empty | yes | The deliveries of the interval; an empty array is an interval without inflow. |
| `inflows[].column` | integer | | | 0 … columns − 1 | yes | Receiving column (mesh face index). |
| `inflows[].volume_m3` | number | m³ | | ≥ 0 | yes | Water delivered over the interval. |
| `inflows[].heat_j` | number | J | | 0 when the volume is 0 | yes | Heat carried, ρ c_p V T relative to 0 °C. |
| `inflows[].placement` | string | | `uniform` | `uniform`, `surface`, `bed`, `elevation`, `density-matched` | no | Layer or layers that receive the water (2.7.3). |
| `inflows[].elevation_m` | number | m | 0 | finite | no; read by `elevation` | Target elevation in the bed's datum. |
| `inflows[].species_mass_kg` | object | kg | {} | each ≥ 0; 0 when the volume is 0 | see Remarks | Mass of each species delivered. |

Remarks:
- Other top-level keys (for example `epoch_utc`) are ignored. Frame times are elapsed seconds on
  the receiver's clock; keep the calendar epoch in `epoch_julian_day` and in the donor's metadata.
- Heat is the water's heat content relative to 0 °C with ρ = 1,000 kg/m³ and c_p = 4,186 J/(kg·K),
  so the inflow temperature is `heat_j` / (`volume_m3` × 4,186,000). Writing `heat_j` 0 for a
  nonzero volume delivers water at 0 °C, not water of unknown temperature.
- Masses are totals, not concentrations: 0.002 kg in 0.01 m³ is 0.2 kg/m³. Entering a concentration
  in `species_mass_kg` delivers the wrong mass by a factor of the volume.
- Every inflow row must list every transported species of the receiver except temperature and age:
  the species of the series, of `conservative_species` and of the reaction deck. Write 0 for a
  species the inflow does not carry. A recorded row that leaves one out is refused when the
  composition loads; a live packet that does fails when its interval is applied (2.7.3).
- Every species named in `species_mass_kg` must be transported (not temperature, age or a benthic
  store). The receiver converts the kilograms into the species' own units: a deck species in
  `kg/m3`, `g/m3`, `mg/L`, `mg/m3` or `ug/L` receives its mass (0.002 kg in 0.01 m³ of an `mg/L`
  species is 200 mg/L), and its `accepted_<id>` and budgets stay in kg. A transported species in any
  other units cannot be converted, so a receiver with recorded or live inflows refuses it before the
  run, with `recorded and live inflows deliver kilograms, which cannot be converted to species '<id>' in '<units>'; declare it in kg/m3, g/m3, mg/L, mg/m3 or ug/L`. The `inflow-deck-units` case delivers into an `mg/L` deck species; the
  `msg-inflow-units` case shows the refusal.
- A species declared in `species` must not also appear in `conservative_species` or the deck.
- `selective-withdrawal` is a placement for withdrawals and is not accepted for inflows.

Messages (all at payload time, after
`composition failed: Component "<id>", argument "recorded_inflows": `):
`unsupported inflow series schema or units`;
`inflow species require kg/m3 and finite nonnegative initial concentration`;
`inflow intervals must be contiguous from zero with unique IDs`;
`Recorded receiver column must be an integer index`;
`invalid inflow column/water/heat/elevation`; `invalid species mass`;
`water-associated heat requires water`; `inflow series contains no intervals`;
`unknown inflow placement '<placement>'; use uniform, surface, bed, elevation or density-matched`;
`[json.exception.out_of_range.403] key '<key>' not found` (a required key is missing) and other
JSON library messages for a wrong type.

### 2.7.3 Delivery and accounting {#fvq_engine_ch2_transfer_accounting}

Purpose:
Explains what the receiver does with one interval, recorded or live, and where the amounts appear
in the outputs.

Remarks:
- **Preconditions.** The interval must start at the receiver's current time (within 10⁻⁸ s) and
  have a positive length; its id must not have been accepted before with different contents.
- **Sources for the interval.** Each inflow row becomes a temporary source in its column for the
  interval, with discharge Q = V / Δt (Δt = `end_s` − `start_s`), temperature
  T = H / (V ρ c_p) and concentration Cₛ = Mₛ / V for each listed species, and the row's
  placement. The sources are removed at the end of the interval.
- **Placement.** `uniform` spreads the inflow over all layers of the column in proportion to their
  thickness; `surface` puts it in layer 0 and `bed` in the bottom layer; `elevation` in the layer
  whose center is nearest `elevation_m`; `density-matched` in the first layer from the surface
  whose density is at least the inflow's density at its temperature, or the bottom layer if there
  is none. Section 2.5.1 (@ref fvq_engine_ch2_placement) describes the same placements for column
  sources.
- **Ownership.** The amounts are already debited from the donor: the donor removed the water,
  heat and mass from its own domain before handing them over, and FVQual adds them exactly once.
  Transfers are one-way: negative volumes are refused, and FVQual never returns water to the donor.
- **Replay.** An interval whose id was accepted before, with identical contents, is acknowledged
  without being applied again and without advancing the clock. The same id with different contents
  is refused. A live run that reads an unchanged packet twice therefore delivers it once.
- **Rollback.** If the solver fails inside the interval, the receiver restores the complete solver
  state of the interval's start and removes the interval from its ledger; the message then ends
  with `; interval rolled back`.
- **Accounting.** Delivered amounts are booked under the `coupled` origin: `budget_water_coupled_in`
  (m³), `budget_heat_coupled_in` (J) and `budget_<id>_coupled_in` (kg). The scalar outputs
  `accepted_water` (m³), `accepted_heat` (J) and `accepted_<id>` (kg) are the cumulative totals of
  all accepted intervals, and the string output `accepted_transfer_id` is the id of the last one
  (the CSV writer does not record string outputs). Chapter 4 (@ref fvq_engine_ch4_reports)
  describes the budget outputs.
- **Checkpoints.** A checkpoint (`saveState`) keeps the ledger of accepted intervals, the index of
  the next recorded interval and the last accepted id, so a restored component neither repeats
  nor skips an interval.

Messages (step; `fvqual run` prints each after `workflow error: component '<id>' failed during update`
as `error [<id>]: advancing the solver: <message>`):
`transfer ID reused with different contents`;
`transfer needs unique ID and interval starting at receiver time`;
`invalid inflow column, amount or heat convention`; `unsupported inflow placement`;
`water-associated heat requires positive water volume`; `receiver has no temperature species`;
`inflow discharge or temperature overflows`; `invalid species identity or mass`;
`species transfer requires a transported species, not temperature, age or a benthic store: '<id>'`;
`recorded and live inflows deliver kilograms, which cannot be converted to species '<id>' in '<units>'; declare it in kg/m3, g/m3, mg/L, mg/m3 or ug/L`;
`inflow concentration overflows`;
`declare mass, including zero, for every incoming species`; `transfer totals overflow`;
`species transfer total overflows: <id>`; `<message>; interval rolled back` and
`<message>; rollback failed: <restore message>`. Recorded rows are checked for the species rule
when the composition loads, so for them `declare mass, including zero, for every incoming species`
is raised only by live inflows. The `msg-inflow-species` case declares a conservative `tracer` and
delivers water without naming it:

@verbinclude msg-inflow-species/case.json

```text
fvqual run case.json
exit 1
composition failed: Component "basin" failed to reach Initialized after initialize()
  - Argument initialization failed: recorded inflow interval 'event/0', row 0, declares no mass for species 'tracer'; declare mass, including zero, for every incoming species
```

Adding `"species_mass_kg": {"tracer": 0}` to the inflow row lets the run complete.

### 2.7.4 Input: `integrated_inflows` {#fvq_engine_arg_integrated_inflows}

Purpose:
Receives one packet of integrated inflows per interval from a live donor component in the same
composition.

Format:
An exchange input, wired with a `connections[]` entry whose `to` is
`{"component": "<FVQual id>", "input": "integrated_inflows"}` and whose `from` names the donor's
packet output. Each update the receiver reads one string from that output and parses it as:

```json
{
  "schema": "hydrocouple.integrated-inflow/1.0",
  "ownership": "already_debited",
  "units": {"time": "elapsed_s", "water": "m3",
            "heat": "J_relative_to_0_degC", "species": "kg"},
  "epoch_julian_day": 2440587.5,
  "id": "outfall/0",
  "start_s": 0, "end_s": 0.7,
  "inflows": [
    {"column": 0, "volume_m3": 1.25, "heat_j": 94185000,
     "placement": "surface", "species_mass_kg": {"tracer": 0.125}}
  ]
}
```

Parameters:

| Key | Type | Units | Default | Valid range | Required | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `schema` | string | | | `hydrocouple.integrated-inflow/1.0` | yes | Packet format. |
| `ownership` | string | | | `already_debited` | yes | Declares that the donor has removed the amounts from its own domain. |
| `units` | object | | | exactly the four pairs shown | yes | Units of the amounts. |
| `epoch_julian_day` | number | Julian day | | the receiver's `epoch_julian_day` (within 10⁻¹⁰ day) | yes | The donor's clock origin. |
| `id` | string | | | | yes | Interval identifier; repeated ids replay (2.7.3). |
| `start_s` | number | s | | the receiver's current time | yes | Interval start, elapsed. |
| `end_s` | number | s | | ≤ `duration_s`; the donor's current time | yes | Interval end, elapsed. |
| `inflows` | array | | | | yes | Rows as in the inflow series (2.7.2): `column` (integer), `volume_m3`, `heat_j`, optional `placement` (default `uniform`), `elevation_m` (default 0) and `species_mass_kg` (default {}). |

Remarks:
- **Provider.** The input accepts an output that holds one string, belongs to a component with a
  physical clock (a time model component) and is not an adapted output. Anything else is refused
  when the connection is made.
- **Schedule.** Schedule the donor before the receiver: each update reads the packet the donor has
  just published. The donor's current time must equal epoch + `end_s` / 86400 (within 10⁻¹⁰ day),
  so a packet the donor has not caught up with is refused. The receiver's next time follows the
  donor's, so the workflow advances both together.
- **Preflight.** Validation and preparation check that the donor's simulation period starts at the
  receiver's `epoch_julian_day` and lasts `duration_s`. Set both on the donor and the receiver.
- **Hosts.** `fvqual run` builds only FVQual components, so it cannot load a donor. Run a live
  coupling from a host that loads the donor model, such as HydroCoupleComposer
  (`HydroCoupleComposer --run <composition> --components <component directory>`).
  [examples/swmm_reservoir/live/composition.json](../../../../examples/swmm_reservoir/live/composition.json)
  wires the OpenSWMM component's `outfall_transfers` output to this input. The Python driver
  `python -m fvqual.coupled` in the same example moves the same packets through the C ABI instead
  of this input (Chapter 5, @ref fvq_engine_ch5_api).
- **Failures.** A packet that fails any check, or a read the donor refuses, fails the update and
  leaves the receiver's state and ledger unchanged (test
  `LiveInflows.InvalidPacketsAndReadFailuresLeaveTheReceiverUnchanged`).
- The same delivery, replay, rollback and accounting rules as for recorded intervals apply (2.7.3).

Messages: `Integrated inflows need one String packet from a component declaring physical time`
(connection); `Choose live integrated inflows or recorded inflows, not both` and
`Donor and receiver must have the same physical epoch and exchange horizon` (validation and
preparation); during a step, `Live inflow donor is unavailable or failed`,
`Unsupported live transfer schema, ownership or units`,
`Live transfer epoch differs from the receiver`,
`Live transfer is outside the horizon or differs from the donor clock`,
`Live inflows must be an array`, `Live receiver column must be an integer index`, the donor's read
message, the JSON library's messages and the delivery messages of 2.7.3.

## 2.8 CE-QUAL-W2 Import {#fvq_engine_ch2_w2}

FVQual reads three kinds of CE-QUAL-W2 input: the bathymetry CSV, time-series files and the initial
vertical profile. The readers are library classes — `W2Bathymetry`
([src/io/w2bathymetry.cpp](../../../../src/io/w2bathymetry.cpp)), `W2TimeSeries` and
`W2VerticalProfile` ([src/io/w2timeseries.cpp](../../../../src/io/w2timeseries.cpp)) — and their one
consumer is the `fvqual-degray` driver ([apps/degray/main.cpp](../../../../apps/degray/main.cpp)),
which runs the DeGray Lake application (@ref fvq_application_ch4_degray). `fvqual run` and the
composition arguments have no W2 input: to model another W2 reservoir, either adapt the driver or
build a mesh package and operations sections from the W2 data. A W2 grid is laterally averaged; the
import keeps that, so the horizontal three-dimensionality of FVQual is not exercised by an imported
chain unless lanes are added (@ref fvq_engine_ch2_w2_mesh).

### 2.8.1 File: bathymetry CSV (`bth*.csv`) {#fvq_engine_ch2_w2_bathymetry}

Purpose:
Segment lengths, orientations, friction, initial water surface and the width of every layer in every
segment, from which FVQual builds a chain of columns with storage curves.

Format:
```text
$,<title text>
,1,2,3,...,IMX
DLX,<length per segment>
ELWS,<initial water surface per segment>
PHI0,<orientation per segment>
FRIC,<friction per segment>
LAYERH,,,...,K
<H1>,<width of layer 1 in segment 1>,...,<width in segment IMX>,1
<H2>,<width of layer 2 ...>,...,2
...
```

Parameters:

| Row | First field | Values | Units | Required | Meaning |
|---|---|---|---|---|---|
| marker | `$` exactly | ignored | | no | Skipped. A first field such as `$Bathymetry` is not the marker and is refused. |
| segment index | empty | segment numbers | | yes | The count of nonblank fields after the first fixes the number of segments, IMX. Must precede every labeled row. |
| `DLX` | `DLX` | one per segment | m | yes | Segment length. |
| `ELWS` | `ELWS` | one per segment | m | no (default `EBOT`) | Initial water-surface elevation. The driver uses the first active segment's value for the whole reservoir. |
| `PHI0` | `PHI0` | one per segment | rad, clockwise from north | no (default 0) | Segment orientation. |
| `FRIC` | `FRIC` | one per segment | Manning n or Chézy, per the W2 model | no (default 0.03) | Read and kept; not used by the driver, which applies Manning 0.03 and does not read W2's `FRICC`. DeGray's file gives 70 in every segment, a Chézy coefficient (its `w2_con.csv` sets `FRICC` CHEZY) and W2's typical value rather than a calibration; at DeGray's conveyance depths that is Manning n = h^(1/6)/C ≈ 0.017 to 0.026, so 0.03 has 1.3 to 3.2 times W2's bed drag. |
| `LAYERH` | `LAYERH` | ignored | | yes | Starts the layer rows. |
| layer | thickness *H* | thickness, then IMX widths, then the layer number | m | at least one | One row per layer, top of the grid first. The trailing layer number is ignored; row order is the layer order. |

Remarks:
- Fields are separated by commas and trimmed; row labels are compared in upper case. In a labeled
  row the reader takes the first IMX **nonblank** numeric fields after the label and skips blank
  ones; more fields than IMX are ignored.
- The **datum is not in the file.** The elevation of the bottom of the grid, `EBOT` from the W2
  control file's location card, is a required argument of the reader. The bottom of layer *k*
  (0 at the top) is EBOT plus the thicknesses of the layers below it.
- Widths must be ≥ 0; thicknesses > 0. A segment whose widths are all 0 is W2 padding at a branch
  end and is **inactive**: it becomes no column. A file with no active segment is refused.
- Labels other than those above, before `LAYERH`, are refused.

Messages (each `<file>:<line>: <message>`, except the last three):
`the segment-index row lists no segments`; `'<label>' appears before the segment-index row`;
`DLX: …`, `ELWS: …`, `PHI0: …`, `FRIC: …`, `layer widths: …` followed by
`'<field>' is not a number` or `expected <IMX> values, found <n>`; `unknown row '<label>'`;
`layer thickness '<field>' is not a number`; `layer thickness must be positive`;
`a layer width is negative`; `<file>: no segments or no layers were read`;
`<file>: every segment has zero width`; `cannot open bathymetry file '<path>'`.

#### How a W2 grid becomes a FVQual mesh {#fvq_engine_ch2_w2_mesh}

| W2 quantity | FVQual quantity |
|---|---|
| Active segment *i* | One quadrilateral column (or several lanes, below). |
| `DLX`, `PHI0` | The chain of segment centers: each segment advances by DLX along (sin PHI0, cos PHI0) from the previous one, starting at (0, 0). |
| Width at the initial surface | The plan width of the column: the width of the layer that contains `ELWS` (the widest layer if none does). Nodes between two segments sit at the mean of the two half-widths. |
| Deepest wetted layer | Column bed: the bottom of the deepest layer with nonzero width. |
| Width *B*(*k*) × `DLX` | The column's hypsography (plan area against elevation), sampled at layer midpoints from the bed up; where W2 narrows upward, the wider area below is held, because a storage curve may not decrease with elevation. |
| Volume | Cell volumes integrate the piecewise-linear area curve exactly between the sigma interfaces (@ref fvq_storage). |

`W2Bathymetry::volumeAt` and `surfaceAreaAt` compute W2's own sums (*B* × DLX × wetted *H* over wet
cells; the width of the layer holding the surface × DLX) as an independent check of the extruded mesh.
The `W2Bathymetry` tests in [tests/test_w2bathymetry.cpp](../../../../tests/test_w2bathymetry.cpp) gate
the mesh volume against them, and against DeGray's published 7.29 × 10⁸ m³ and 5.09 × 10⁷ m² at
123.80 m with `EBOT` = 66.35 m when the DeGray inputs are present.

**Lanes.** `toLateralMeshDefinition` lays each segment out several cells wide, and `planLateralCells`
chooses the number of lanes per segment so that no lane is narrower than a minimum width. Lane *l* of
*L* in a segment of half-width *H*₀ at the initial surface spans [−*H*₀ + 2*H*₀*l*/*L*,
−*H*₀ + 2*H*₀(*l*+1)/*L*] across the channel, and its plan area at elevation *z* is DLX times that span's
overlap with [−*B*(*z*)/2, *B*(*z*)/2]. The lanes' areas sum to the section's, so the volume at every
stage equals the one-column chain's. Columns are ordered segment-major.

Messages (mesh building):
`no active segments to build a mesh from`;
`segment <i> has no width at the initial water surface`;
`the mesh has <n> columns but the bathymetry has <m> active segments`;
`segment <i> has fewer than two wetted layers, so it has no storage curve` (and, with lanes,
`segment <i> lane <l> has fewer than two wetted layers, so it has no storage curve; try fewer lateral cells`);
`lateralCells must be at least 1`;
`the lateral plan covers <n> segments but the bathymetry has <m>`; and the storage-curve checks
`hypsography needs at least two samples to interpolate between`,
`hypsographic elevations must increase strictly`, `hypsographic area must be non-negative`,
`hypsographic area must not decrease with elevation`,
`attach the horizontal mesh with build() before setting hypsography`.

### 2.8.2 File: time series (`*.npt`) {#fvq_engine_ch2_w2_series}

Purpose:
Meteorology, branch inflow, inflow temperature, outflow and per-segment records, each a Julian-day
column followed by data columns.

Format:
```text
<title line>

JDAY   <NAME1>  <NAME2> ...
<day>  <value>  <value> ...
```

Remarks:
- Fields are separated by whitespace. A line whose fields are all numbers is data; any other line is
  a header. The last header before the first data line names the columns; its first name (normally
  `JDAY`) is dropped and the rest name the data columns. Names are matched without regard to case.
- If the header does not name as many columns as the first data row has values, the columns are
  named `COL1`, `COL2`, …. Every later row must have the same number of values.
- Julian days may repeat but must not decrease.
- Values are interpolated linearly in Julian day and **clamped** to the first and last records;
  there is no extrapolation.
- A **wrapped record** continues on following lines with no day. The caller states how many values
  a record has (the driver passes the bathymetry's segment count for `wsc.npt`); continuation lines
  must be all numbers.

Messages:
`a data row needs a Julian day and at least one value`;
`file ended part way through a record: wanted <n> values, have <m>`;
`expected the rest of a record, found text`; `record has <n> values but <m> were expected`;
`row has <n> values but the header named <m>`; `Julian days must not go backwards`;
`no data rows`; `cannot open time-series file '<path>'`.

### 2.8.3 File: vertical profile (`vpr.npt`) {#fvq_engine_ch2_w2_profile}

Purpose:
Initial temperature (and constituent) profiles, one value per wetted layer from the surface down.

Format:
```text
<title line>
TEMP   T2I  T2I  T2I
       15.0 13.0 11.0
```

Remarks:
- A non-numeric line whose second field is `T2I` or `C2I` (any case) starts a profile named by its
  first field. Every following all-numeric line adds its values to that profile, across as many lines
  as needed. Other non-numeric lines, including the title, are skipped; numbers before the first
  profile header are ignored.
- The driver reads `TEMP`. Its values belong to the layers that are wet at the initial surface in any
  active segment, surface first; their number is a check on `EBOT` (DeGray's 28 values match 28 wetted
  layers at 123.80 m). If the counts differ, the driver maps the profile linearly over the depth
  instead.

Messages:
`<file>: no profiles found`; `cannot open vertical-profile file '<path>'`.

### 2.8.4 The DeGray driver, `fvqual-degray` {#fvq_engine_ch2_w2_degray}

Purpose:
Runs the DeGray Lake case of CE-QUAL-W2 (March to December 1980) from its W2 input directory.

Format:
```sh
fvqual-degray <input-dir> [<output-dir> [<end-day> [kepsilon [<mode>]]]]
```

| Argument | Default | Meaning |
|---|---|---|
| `<input-dir>` | `FVQUAL_DEGRAY_DIR` | Directory holding the files below. Without it or the variable the driver prints its usage and exits 1. |
| `<output-dir>` | `.` | Where the CSV outputs are written; created once the inputs have been read and checked. |
| `<end-day>` | 358.7 | Last Julian day, a number in (64.5, 358.7]; the run starts at day 64.5. |
| `kepsilon` | off | Fourth argument: the k–ε turbulence closure instead of Richardson damping. |
| `<mode>` | none | Fifth argument, a diagnostic switch: `nohyps` (no storage curves), `nomix`, `scalar_nomix`, `viscosity_nomix`, `nowind` (drag 0), `nosources` (no inflow or outflow). |

| Environment variable | Default | Meaning |
|---|---|---|
| `FVQUAL_DEGRAY_DIR` | unset | The input directory when no argument gives it. |
| `FVQUAL_LAYERS` | 30 | Sigma layers, an integer of at least 4. |
| `FVQUAL_LANES` | 1 | Maximum lanes per segment, an integer of at least 1. |
| `FVQUAL_MIN_CELL` | 0 | Minimum lane width (m) for the lane plan, a nonnegative number. |
| `FVQUAL_MAX_DT` | 300 | Maximum internal step (s), finite and positive. |
| `FVQUAL_OUTLET_ELEVATION` | unset | Draw the release by selective withdrawal (point sink, angle 3.14) at this elevation instead of uniformly. |
| `FVQUAL_HEAT_AUDIT` | 0 | 1 writes the per-cell heat-transport audit. |
| `FVQUAL_TRACE_COLUMN` | unset | Column index for a per-step trace. |

Input files and what the driver maps them to:

| File | Columns used | FVQual input |
|---|---|---|
| `bth1.csv` | all rows, `EBOT` = 66.35 m fixed in the driver | Mesh, beds and storage curves (2.8.1). |
| `vpr.npt` | `TEMP` | Initial temperature at every cell center, interpolated between wetted-layer centers. |
| `met.npt` | `TAIR`, `TDEW`, `WIND`, `PHI`, `CLOUD` (all required) | Air temperature, dew point, wind speed, wind direction π/2 − `PHI`, cloud fraction `CLOUD`/10; shortwave computed from clear-sky radiation at latitude 34.2° and the cloud fraction. |
| `wsc.npt` (optional) | one value per segment | Wind-speed multiplier per column (sheltering). A file that is present but cannot be read stops the driver. |
| `qin_br1.npt` | first data column | Branch inflow (m³/s), density-placed, split over the head lanes by area. |
| `tin_br1.npt` | first data column | Inflow temperature (°C). |
| `qot_br1.npt` | first data column | Dam release (m³/s), uniform over depth (or selective, above), split over the dam lanes by area. |

Remarks:
- A setting that is not a valid value (an argument, or `FVQUAL_LAYERS`, `FVQUAL_LANES`, `FVQUAL_MIN_CELL`, `FVQUAL_MAX_DT`, `FVQUAL_OUTLET_ELEVATION`) is refused with a message rather than replaced by its default.
- Every forcing file must cover day 64.5 to the end day, or the driver stops with
  `forcing does not cover requested simulation interval`.
- Forcing is sampled at the start of each internal step; steps end at every forcing record and at
  each daily report.
- Fixed settings: Manning 0.03 (not W2's `FRIC`; see the `FRIC` row above), wind function
  exponent 2, wind height 10 m, evaporation height 2 m, roughness length 0.01 m, solar attenuation
  0.45 1/m, minimum layer thickness 0. Every column must be wet at the initial surface.
- The output files are listed in Chapter 3 (@ref fvq_engine_ch3_degray_outputs). Exit status is 0 on
  success and 1 on any failure.

Example:
A two-segment branch, three 2 m layers, padded by inactive segments 1 and 4, with forcing for one day
(these inputs were run with `fvqual-degray`, not by an example test, because the example driver runs
only `fvqual`):

```text
$,Tiny two-segment branch
,1,2,3,4,
DLX,500.0,500.0,500.0,500.0,
ELWS,72.0,72.0,72.0,72.0,
PHI0,1.5708,1.5708,1.5708,1.5708,
FRIC,0.03,0.03,0.03,0.03,
LAYERH,,,,,K
2.0,0.0,140.0,120.0,0.0,1
2.0,0.0,120.0,100.0,0.0,2
2.0,0.0,80.0,60.0,0.0,3
```

```text
Tiny vertical profile
TEMP      T2I     T2I     T2I
          15.0    13.0    11.0
```

```text
Tiny meteorology
JDAY    TAIR    TDEW    WIND    PHI     CLOUD
64.0    12.0    6.0     3.0     0.0     5.0
65.0    14.0    7.0     2.0     0.5     2.0
```

`qin_br1.npt`, `tin_br1.npt` and `qot_br1.npt` have the same form with one column (`QIN` 2.0, `TIN`
11.0, `QOT` 2.0 on days 64 and 65). With `EBOT` = 66.35 m the grid's top is 72.35 m and the 72.0 m
surface lies in layer 1:

```text
FVQUAL_LAYERS=4 fvqual-degray in out 64.51
mixing: Richardson damping
DeGray: 2 columns x 4 layers, surface 72.00 m, volume 5.745e+05 m3, area 1.3e+05 m2
wind sheltering: none (no wsc.npt) - full open-water stress
report day 64.50000 (0 steps)
report day 64.51000 (3 steps)
ran 3 internal steps to day 64.51; wrote degray_daily.csv, degray_profiles.csv and degray_final_profile.csv to out
exit 0
```

The volume equals W2's sum: segment 2 holds (140 × 1.65 + 120 × 2 + 80 × 2) × 500 = 315,500 m³ and
segment 3 (120 × 1.65 + 100 × 2 + 60 × 2) × 500 = 259,000 m³, 574,500 m³ in all; the area is
(140 + 120) × 500 = 130,000 m². The air temperature at day 64.5 is 13 °C, halfway between the two
records.
