@page fvq_engine_appendix_a_messages APPENDIX A - Error and Warning Messages

@tableofcontents

This appendix lists every error and warning message FVQual can print: the `fvqual` command line,
the FVQual component inside a composition, the C ABI and the `fvqual-degray` validation driver.
Each entry gives the text as printed, the code that raises it, the condition that raises it and
what to change. Inserted values are shown as `<name>` placeholders. Messages are grouped by the
part of FVQual that raises them, in the order a run meets them.

## A.1 How FVQual Reports a Failure

A message reaches the user through one of three channels:

| Channel | Where the text appears | Status |
| --- | --- | --- |
| The `fvqual` command line | standard error (results and reports on standard output) | exit status 0 on success, 1 on every failure |
| The FVQual component, in any host | the component's error list (`errors()`), with severity Fatal for a failure and Warning for a warning; the component's status becomes Failed on a failure | the host decides what to print |
| The C ABI | `fvq_last_error()` on the calling thread | an `FVQ_*` status code (A.12) |

Under `fvqual run`, a component message is wrapped by the stage that raised it. The table shows
what is printed for each stage; Chapter 2 (@ref fvq_engine_ch2_run "Section 2.1.6") describes the
stages.

| Stage | Printed by `fvqual run` | Sections |
| --- | --- | --- |
| Reading and parsing the document | `composition failed: <message>` | A.3.1 |
| Reading one argument's payload | `composition failed: Component "<id>", argument "<argument>": <message>` | A.3, A.4.1 |
| Initializing the component, including the preparation it rehearses | `composition failed: Component "<id>" failed to reach Initialized after initialize()` followed by the line `  - Argument initialization failed: <message>` | A.3 to A.11 |
| Workflow validation | `invalid composition: component '<id>': <problem>`, one line per problem | A.3.2 |
| A step | `workflow error: component '<id>' failed during update`, then `error [<id>]: <message>` | A.1 below |
| Recording, finishing | the messages of A.2 | A.2 |

A component that fails while it initializes reports every configuration problem it found, joined
by "; ", so one run lists them all. The stage prefixes inside the message
(`building the horizontal mesh: `, `configuring reservoir operations: `, `compiling kinetics: `,
...) name the step of preparation that failed (A.3.6).

**Component messages.** `fvqual run` prints every warning-or-worse entry of each component's error
list once, when it appears: a failure reason as `error [<id>]: <message>` (after the workflow's line
`workflow error: component '<id>' failed during update` for a step), and a warning as
`warning [<id>]: <message>` (for example `air temperature input ignored: <message>`, A.3.7). The
workflow's own warnings, such as connection findings, print as `workflow warning: <message>`. The
lists are not drained: the run manifest records them as well.

**Library texts.** Some messages are written by libraries FVQual uses and keep their wording: the
HydroCouple SDK's composition, argument, mesh and sigma readers (A.3.1, A.8.4); the JSON library
(`[json.exception.out_of_range.403] key '<key>' not found`,
`[json.exception.type_error.302] type must be number, but is string`, parse errors); and the C++
library.

## A.2 Command Line {#fvq_engine_msg_cli}

The `fvqual` executable ([apps/fvqual/main.cpp](../../../../apps/fvqual/main.cpp),
[apps/fvqual/runcommand.cpp](../../../../apps/fvqual/runcommand.cpp),
[apps/fvqual/meshimport.cpp](../../../../apps/fvqual/meshimport.cpp)) prints these messages
itself. Messages from the mesh and composition code it calls are printed after `error: ` (mesh
commands) or `composition failed: ` (`run`) and are listed in A.3 to A.8. Chapter 3
(@ref fvq_engine_ch3_files) describes the commands.

### A.2.1 Commands and usage

`fvqual` with no command, or an unknown one, prints the usage text below to standard output and
exits 1; `fvqual help`, `--help` and `-h` print it and exit 0. `fvqual version` (or `--version`)
prints the version.

```text
fvqual 0.1.0-alpha.1
3D unstructured finite-volume hydrodynamic and water-quality model

Usage:
  fvqual mesh <mesh.nc> [options]   Inspect a UGRID mesh and its sigma grid
  fvqual import-mesh <input> <output.mesh.json> [metadata options]
  fvqual inspect-mesh <package.mesh.json> [--report <new report.json>]
  fvqual run <composition.json>     Run a composition, recording a manifest
  fvqual version                    Print the version
  fvqual help                       Print this message

Options for 'mesh':
  --layers <n>        Number of sigma layers (default 10)
  --theta <value>     Song-Haidvogel stretching intensity (default 0 = uniform)
  --surface <z>       Uniform initial water-surface elevation, m (default 0)
  --min-thickness <t> Minimum layer thickness, m (default 0.05)
  --haney-limit <r>   Steepness-ratio limit for screening (default 0.2)
  --mesh-name <name>  UGRID mesh topology variable (default: first found)
```

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `error: unknown command '<command>'` | `apps/fvqual/main.cpp`, `main` | The first argument is not `mesh`, `import-mesh`, `inspect-mesh`, `run`, `version` or `help`. The usage text follows. Check the spelling. |

### A.2.2 `fvqual mesh`

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `error: 'mesh' needs a NetCDF file path` | `runMeshCommand` | No path follows `mesh`. Give a UGRID NetCDF file or a mesh package manifest. |
| `error: <flag> needs a value` | `argumentValue` | An option (`--layers`, `--theta`, `--surface`, `--min-thickness`, `--haney-limit`, `--mesh-name`) is the last word on the line. Give its value. |
| `error: unknown option '<flag>'` | `runMeshCommand` | The word is not one of the options in the usage text. |
| `error: this build has NetCDF support disabled; reconfigure with -DFVQual_USE_NETCDF=ON` | `runMeshCommand` | The executable was built without NetCDF, so it cannot read meshes. Rebuild with `-DFVQual_USE_NETCDF=ON`. |
| `error: reservoir sigma extrusion requires declared bed elevations` | `runMeshCommand` | The path ends in `.json` and the package's elevation kind is not `bed-elevation`. Import the mesh with `--elevation-kind bed-elevation` when its z values are the reservoir bed. |
| `error: <message>` | `runMeshCommand` | Reading the file, building the horizontal mesh or extruding the layers failed; the message is the reader's (SDK), A.8.1 or A.8.2. |
| `error: the mesh carries no node elevations; FVQual needs bathymetry to build a sigma grid` | `runMeshCommand` | The UGRID mesh has no node z variable. Use a mesh with bed elevations at the nodes. |
| `error: <flag> needs an integer, got '<text>'` | `integerValue` | `--layers` is not a whole number (`--layers abc`). Give an integer. The `msg-mesh-option` case runs it. |
| `error: <flag> needs a number, got '<text>'` | `numberValue` | `--theta`, `--surface`, `--min-thickness` or `--haney-limit` is not a finite number. Give one. |

On success the command prints its report (`mesh`, `nodes`, `faces`, `edges`, `layers`, `cells`,
`plan area`, `water volume`, `min centroid` and the Haney steepness summary) and exits 0, or 1 when
the Haney screen fails. Section 2.3.6 (@ref fvq_engine_ch2_mesh_command) describes the report.

### A.2.3 `fvqual import-mesh` and `fvqual inspect-mesh`

With fewer than two paths, `import-mesh` prints its usage on one line and exits 1:

- `usage: fvqual import-mesh <SWMM-or-SMS-file> <output.mesh.json> --crs <projected CRS or LOCAL> --datum <vertical datum> --elevation-kind <bed-elevation|terrain-elevation> [--xy-units m|ft|us-survey-ft] [--z-units ...] [--depth-units ...]`

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `error: mesh import option needs a value` | `importMeshCommand` | An option is the last word on the line; options come in flag-value pairs. |
| `error: unknown mesh import option: <flag>` | `importMeshCommand` | The flag is not `--crs`, `--datum`, `--elevation-kind`, `--xy-units`, `--z-units` or `--depth-units`. |
| `error: <message>` | `importMeshCommand` | The SDK importer refused the file or its metadata (for example `mesh package outputs already exist; choose a new destination`), the horizontal mesh failed a check (A.8.1), or the package could not be written. Section 2.3.2 (@ref fvq_engine_ch2_import_mesh) lists the importer's requirements. |
| `usage: fvqual inspect-mesh <package.mesh.json> [--report <report.json>]` | `inspectMeshCommand` | No package path follows `inspect-mesh`. |
| `error: inspect-mesh accepts only --report <new report.json>` | `inspectMeshCommand` | A word after the package path is not `--report`, or `--report` has no path. |
| `error: declared boundary endpoints must identify an exterior mesh edge` | `inspectMeshCommand` | A boundary in the package names two nodes that do not form an edge on the mesh's outer boundary. Correct the boundary node pairs in the source file and import again. |
| `error: report exists; choose a new path` | `inspectMeshCommand` | The `--report` file already exists; the command never overwrites a report. |
| `error: cannot write mesh report` | `inspectMeshCommand` | The report file could not be written (for example, its directory does not exist). |

On success `import-mesh` prints `saved <path>`, the triangle, quad and boundary counts and
`coordinate units m; elevation positive up in <datum>`. `inspect-mesh` prints its qualification
report, whose `qualification_note` always reads "Geometry inspection does not establish
bathymetry, wet columns or solver convergence. Boundary loops require comparison with the intended
outline; holes are not automatically gaps."

### A.2.4 `fvqual run`

Without a composition path the command prints `usage: fvqual run <composition.json` followed by
`|.yaml>` and exits 1:

- `usage: fvqual run <composition.json|.yaml>`

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `composition failed: <message>` | `runCompositionCommand` | The SDK could not read, parse or apply the document, or a component failed to initialize. The message is one of A.3 to A.11. |
| `fvqual run drives time-stepped compositions; pull-driven ones need a pulling host` | `runCompositionCommand` | `workflow.strategy` is `pull_driven`. Use `time_stepped` (or leave the workflow out). |
| `fvqual run couples components by time lag only: FVQual's update advances its clock, so workflow.iterations_per_group must be 1` | `runCompositionCommand` | `workflow.iterations_per_group` is not 1. A sweep re-runs each member's update, and FVQual's update advances its clock, so FVQual cannot iterate a cyclic group to a fixed point. Remove the key or set it to 1. The `msg-iterations-per-group` case runs it. |
| `writer type "<type>" is not available in fvqual run; csv is` | `runCompositionCommand` | A `writers[]` entry has a type other than `csv`. Remove it or change it to `csv`. |
| `IO thread failed to start (code <n>)` | `runCompositionCommand` | A CSV writer could not initialize (for example, its file could not be opened). Check the writer paths. |
| `workflow wiring failed: <message>` | `runCompositionCommand` | The SDK workflow refused a component. Internal; report it with the composition. |
| `invalid composition: <problem>` | `runCompositionCommand` | Workflow validation found a problem, printed one per line as `component '<id>': <problem>` with a problem of A.3.2 or A.4.3. |
| `workflow error: <message>` | `runCompositionCommand` | The workflow failed. The message is usually `component '<id>' failed during update`; the component's own reason follows as `error [<id>]: <message>`. |
| `workflow warning: <message>` | `runCompositionCommand` | A workflow warning, such as a connection finding. |
| `error [<id>]: <message>`, `warning [<id>]: <message>` | `runCompositionCommand` | An entry of component `<id>`'s error list (A.3 to A.11), printed once when it appears. |
| `composition failed to prepare` | `runCompositionCommand` | A component failed while the workflow prepared it; its reason follows as `error [<id>]: <message>`. |
| `fvqual run requires live FVQual components for time-stamped output` | `runCompositionCommand` | A component block has `execution.mode` "open", so the SDK substituted a recorded-results component. Open recorded results in another host. |
| `components reached different times; output requires a shared time coordinate` | `runCompositionCommand` | Two FVQual components stand at different times after a step. Give every component the same `coupling_interval_s` and `duration_s`. |
| `recording output: <message>` | `runCompositionCommand` | The SDK could not capture an output for the CSV file, for example `nonfinite recorded interface elevation` when the state has turned NaN (A.9). Find the input that produced the non-finite value. |
| `writer error (code <n>)` | `runCompositionCommand` | The writer thread failed while a snapshot was queued. Check disk space and the writer paths. |
| `composition did not finish within its maximum steps (<n>)` | `runCompositionCommand` | The workflow did not report Done within `workflow.max_steps` (1,000,000 when 0). Raise `max_steps`. |
| `IO finished with error code <n>` | `runCompositionCommand` | A writer failed while closing its file. |
| `run manifest failed: <message>` | `runCompositionCommand` | The run manifest could not be written; the message is the SDK recorder's. |

On success the command prints `completed <n> steps; manifest at <path>` and exits 0.

## A.3 Composition and Component Arguments {#fvq_engine_msg_component}

These messages concern the composition document and the FVQual component's arguments
([src/component/fvqualcomponent.cpp](../../../../src/component/fvqualcomponent.cpp),
[src/component/operationsargument.cpp](../../../../src/component/operationsargument.cpp),
[src/component/fvqualdifferentiation.cpp](../../../../src/component/fvqualdifferentiation.cpp)).
Unless a row says otherwise, a message is raised while the component initializes and is printed
after `composition failed: Component "<id>" failed to reach Initialized after initialize()` and
`  - Argument initialization failed: `. Section 2.2 (@ref fvq_engine_ch2_arguments) describes each
argument.

### A.3.1 Composition document (HydroCouple SDK)

The SDK reads the document and the generic argument payloads. The messages FVQual users meet most
often are listed here; the SDK manual's composition reference lists the rest. All are printed after
`composition failed: `.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `Cannot open composition document: <path>` | SDK (`ModelInitializer`, reading the file) | The path given to `fvqual run` does not exist or cannot be read. |
| `JSON parse error: <parser message>` | SDK (`ModelInitializer`, parsing JSON) | The document is not valid JSON; the parser message gives the line and column. |
| `YAML parse error in <path>: <parser message>` | SDK (`ModelInitializer`, reading the file) | The `.yaml` or `.yml` document is not valid YAML. |
| `"schema_version" must be a string (e.g. "1.0")` | SDK (`CompositionSpec`, parsing) | `schema_version` is a number. In JSON quote it; in YAML leave it out, because the YAML reader turns a quoted 1.1 into a number (2.1.2). |
| `Unsupported composition schema_version "<version>"; this SDK reads version 1.x` | SDK (`CompositionSpec`, parsing) | The version does not start with `1.`. |
| `Every components[] entry must be an object with a string "id"` | SDK (`CompositionSpec`, parsing) | A component block is not an object or has no string `id`. In YAML an id such as `001` or `on` becomes a number or a boolean (2.1.2); start ids with a letter. |
| `Duplicate component id "<id>" in components[]` | SDK (`CompositionSpec`, parsing) | Two component blocks share an id. |
| `Component "<id>" has no argument "<argument>"` | SDK (`ModelInitializer`, checking ids) | An `arguments` key is not an FVQual argument id (2.2.1). Check the spelling: ids are lower case with underscores. |
| `Component "<id>", argument "<argument>": <message>` | SDK (`ModelInitializer`, applying arguments) | The argument's reader refused the payload; the message is the reader's (rows below, A.4.1). |
| `Expected JSON array of values` | SDK (`Argument1D`) | A numeric argument's payload is neither an array nor an object with a `values` array (for example `"layer_count": 3`). Write `{"values": [3]}`. |
| `Expected JSON object` | SDK (`IdBasedArgument`) | `conservative_species` or `reaction_constants` is not an object. |
| `identifiers/values must be arrays of equal length` | SDK (`IdBasedArgument`) | The parallel-array form has arrays of different lengths. |
| `Cannot open file: <path>` | SDK (`readReference`) | A referenced file does not exist at the resolved path. Relative `@uri` paths are relative to the composition; `values`-form paths to the working directory (2.1.5). |
| `No resolver is installed for '<scheme>' URIs, so this argument cannot read <uri>` | SDK (`readReference`) | An `@uri` names a scheme other than `file:`; `fvqual run` installs no resolver. Use a local path. |
| `Component "<id>" failed to reach Initialized after initialize()` | SDK (`ModelInitializer`, applying arguments) | The component failed to initialize; the next line, `  - Argument initialization failed: <message>`, gives FVQual's message. |
| `component '<id>': <problem>` | SDK workflow validation | Printed after `invalid composition: `; the problem is one of A.3.2 or A.4.3. |
| `component '<id>' failed during update` | SDK workflow | Printed after `workflow error: `, then the component's reason; see A.1. |

### A.3.2 Geometry, clock and vertical grid

The checks marked "validation" are collected by `configurationProblems`: they run while the
component initializes and again when the workflow validates, and all of them are reported at once,
joined by "; ".

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `geometry_counts needs two values and geometry_values needs six` | `readGeometryArguments` | One of the slot arrays has the wrong length. Give exactly [columns, layers] and the six values of 2.2.3. |
| `geometry arguments were not created` | `readGeometryArguments` | Internal; the component's arguments do not exist. Report it. |
| `conditional_species_derivatives needs one value: 0 or 1` | `initializeArguments` | The flag has another value or length. |
| `epoch_julian_day requires one value` | `initializeArguments` | The epoch array is empty or longer than one. |
| `layer_count requires one value` | `readReservoirArguments` | `layer_count` holds more or fewer than one value. |
| `<argument> requires one finite value` | `readReservoirArguments` | `duration_s`, `coupling_interval_s`, `horizontal_diffusivity_m2_s`, `maximum_time_step_s` or one of the hydrodynamic coefficients of 2.2.25 holds more or fewer than one value, or a value that is not finite. |
| `coriolis_parameter_s_inv must not exceed 2 Omega = 1.4584e-4 1/s in magnitude (f = 2 Omega sin(latitude), not the latitude)` | `readReservoirArguments` | \|f\| is above twice Earth's rotation rate, its value at a pole; usually a latitude given in degrees. Give f = 2Ω sin(latitude) in 1/s. |
| `vertical_mixing_closure must be richardson or k-epsilon, not '<text>'` | `readReservoirArguments` | The closure is neither `richardson` nor `k-epsilon` (2.2.26). |
| `<argument> sets the Richardson closure, which vertical_mixing_closure k-epsilon replaces` | `readReservoirArguments` | `neutral_viscosity_m2_s`, `background_viscosity_m2_s`, `background_diffusivity_m2_s` or `convective_mixing_m2_s` is given with `k-epsilon`, which does not use them. Remove it, or use `richardson`. |
| `salinity_species '<id>' is not a registered species` | `initializeArguments` | No conservative, deck or inflow species has that id. |
| `salinity_species '<id>' must be a transported species in kg/m3 (salinity in kg/m3, about PSU)` | `initializeArguments` | The species is temperature, age or a benthic store, or is declared in units other than `kg/m3`. |
| `<argument> must be nonnegative` | `readReservoirArguments` | `horizontal_viscosity_m2_s`, `neutral_viscosity_m2_s`, `background_viscosity_m2_s`, `background_diffusivity_m2_s` or `convective_mixing_m2_s` is negative. |
| `layer_count disagrees with sigma_interfaces` | `readReservoirArguments` | Both are given and `sigma_interfaces` does not have `layer_count` + 1 values. |
| `<argument> has an incompatible shape` | `readReservoirArguments` | An initial-state argument has a length other than those allowed: `initial_surface_elevation_m` 1 or one per column; `initial_temperature_c` 1, one per layer or one per cell; the velocities 1 or one per cell (2.2.12 to 2.2.14). |
| `<argument> must be finite` | `readReservoirArguments` | An initial-state value is not finite; only a host that sets values directly can cause it. |
| `diffusivity must be nonnegative and maximum time step must not be less than the minimum` | `readReservoirArguments` | `horizontal_diffusivity_m2_s` < 0, or `maximum_time_step_s` < 0.001 s. |
| `model epoch and horizon must be finite Julian days` | `configurationProblems` (validation) | The epoch, or the epoch plus the duration, is not finite; JSON input cannot cause it. |
| `initial temperature must be finite` | `configurationProblems` (validation) | `geometry_values[3]` is not finite; JSON input cannot cause it. |
| `column count must be at least 1` | `configurationProblems` (validation) | `geometry_counts[0]` < 1 without a mesh. |
| `layer count must be at least 1` | `configurationProblems` (validation) | The resolved layer count is < 1. |
| `basin length must be positive` | `configurationProblems` (validation) | `geometry_values[0]` ≤ 0; it is checked even when a mesh is supplied. |
| `basin width must be positive` | `configurationProblems` (validation) | `geometry_values[1]` ≤ 0. |
| `basin depth must be positive` | `configurationProblems` (validation) | `geometry_values[2]` ≤ 0. |
| `coupling interval must be positive` | `configurationProblems` (validation) | The coupling interval is ≤ 0. |
| `end time must be positive` | `configurationProblems` (validation) | The duration is ≤ 0. |
| `coupling interval exceeds the end time, so the run would finish before its first exchange` | `configurationProblems` (validation) | The coupling interval is longer than the duration. Shorten the interval or lengthen the run. |

The `msg-configuration-problems` case shows two problems reported together:

@verbinclude msg-configuration-problems/case.json

```text
fvqual run case.json
exit 1
composition failed: Component "basin" failed to reach Initialized after initialize()
  - Argument initialization failed: basin length must be positive; coupling interval exceeds the end time, so the run would finish before its first exchange
```

The SDK sigma checks of `sigma_interfaces` (`sigma distribution must span [0, 1] exactly`, ...)
are listed in A.8.4.

### A.3.3 Mesh argument

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `mesh exceeds FVQual component column index range` | `initializeArguments` | The mesh has more than 2,147,483,647 faces. |
| `FVQual reservoir mesh requires declared bed elevations, not terrain` | `initializeArguments` | The mesh package's elevation kind is not `bed-elevation`. Import the mesh with `--elevation-kind bed-elevation` when its z values are the reservoir bed. |
| `imported boundary '<type>' needs an explicit FVQual boundary mapping` | `initializeArguments` | The package declares a boundary of a type other than `WALL` and no `open_boundaries` row lists its two nodes in `node_pairs`. Map it in `open_boundaries` (2.4.4). |
| `A mesh is never inlined into a document; pass {"@uri": "<mesh file>"} or bind the argument with @from` | SDK (`PolyhedralSurfaceArgument`, payload) | The `mesh` payload is neither an `@uri` reference nor a binding. |
| `Remote UGRID meshes ("<uri>") are not yet supported; pass a local file or bind the argument to a mesh-producing component` | SDK (`PolyhedralSurfaceArgument`, payload) | The `@uri` has a scheme other than `file:`. |

### A.3.4 Species and reaction deck selection

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `kinetics_file requires one reaction-deck reference` | `ReactionDeckArgument::initialize` (payload) | The `kinetics_file` payload is an array or `values` array that does not hold exactly one string. |
| `choose an inline reaction deck or kinetics_file, not both` | `initializeArguments` | Both `kinetics_file` and a non-empty `reaction_deck` section are given. Keep one. |
| `invalid conservative species identifier or initial concentration: <id>` | `registerConfiguredSpecies` | A `conservative_species` id is reserved (`temperature`, `eta`, `water_depth`, `velocity_x`, `velocity_y`, `cell_volume`, `water_volume`, `heat_inventory`, `accepted_water`, `accepted_heat`, or a name starting with `__`, `inventory_`, `accepted_` or `budget_`), contains a character other than letters, digits, `_` and `-`, or its value is negative. Rename the species or correct the value. |
| `species identifier is unsafe or collides with a reservoir output: <id>` | `registerConfiguredSpecies` | A species declared by the reaction deck or the inflow series has a reserved name, a name starting with `inventory_`, `accepted_`, `budget_` or `__hc_`, or a character other than letters, digits, `_` and `-`. Rename it in the deck or the series. |

A species declared twice (in the deck, the inflow series and `conservative_species` together)
fails with the registry's `species '<id>' is already registered` (A.7.1).

### A.3.5 Operations section wrapper

The eight operations arguments read a wrapper object (2.2.21). Their payload messages are printed
after `composition failed: Component "<id>", argument "<section>": `.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `operations require JSON or a local JSON file` | `OperationsArgument::initialize` (payload) | A host passed the payload in a representation other than JSON or a file. |
| `expected fvqual.operations/1.0 with matching section and value` | `OperationsArgument::initialize` (payload) | The wrapper's `schema` is not `fvqual.operations/1.0`, its `section` differs from the argument id, or it has keys other than `schema`, `section` and `value`; or an inline payload is the bare value. A file named by `{"@uri": ...}` may hold the wrapper or the bare value (2.1.3). |
| `timeseries '<id>': ...` and the schedule-form messages of 2.4.1 and 2.4.5 | `expandSeriesReferences` (payload, through the validation copy; preparation under `configuring reservoir operations: `) | A `timeseries` row or a file it names could not be read, a schedule names an unknown series, mixes series and records, or asks for a linear ramp over a step series. The message names the series and, for a file, its line. |
| `incorrect operation value shape` | `OperationsArgument::initialize` (payload) | `value` is not an object (`meteorology`), a string (`reaction_deck`) or an array (the other five). |
| `operations serialize as JSON` | `OperationsArgument::serialize` | A host asked for the section in a representation other than JSON. |
| `missing probe argument` | `validateOperationsEdit` | Internal: the validation copy lacks an argument. Report it. |
| `operation configuration failed` | `validateOperationsEdit` | The validation copy failed without a message. Report it with the composition. |

A host that edits an operations section after the component has initialized has the whole
configuration validated on a copy first; the edit is refused with the copy's message (A.5).

### A.3.6 Preparation stages

The component prepares its model in this order; each stage prefixes the message of the code it
calls. Because the component rehearses the preparation on a copy while it initializes, these
messages appear at initialization under `fvqual run`.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `building the horizontal mesh: <message>` | `prepare` | The mesh failed a geometry check (A.8.1). |
| `initial water surface must lie above bed in every face` | `prepare` | A column's initial surface (from `initial_surface_elevation_m`, the package's initial depth, or 0 m) is at or below its bed. Raise the surface or correct the bed datum. |
| `building the layered mesh: <message>` | `prepare` | The vertical grid could not be built (A.8.2). |
| `initialising the solver: <message>` | `prepare` | The solver refused its configuration (A.9.1). |
| `Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.` | `prepare` | A `meteorology` section is given together with `met_air_temperature` or a wired `air_temperature` input. Keep one weather source. |
| `met_air_temperature covers days <first> to <last>; it must cover the run, day 0 to <end>` | `prepare` | The series starts after day 0 or ends before the end of the run, where it would interpolate to NaN and turn every temperature NaN. Extend the record, or wire an `air_temperature` input instead. The `msg-met-short` case raises it. |
| `a rate law uses __LIGHT__, but no shortwave reaches the light field; give met_air_temperature or a meteorology section` | `prepare` | The deck has a law that reads `__LIGHT__`, and nothing lights the field: in a composition its light is the meteorology's shortwave. Add `met_air_temperature` or a `meteorology` section. The `msg-light-dark` case raises it. |
| `configuring reservoir operations: <message>` | `prepare` | An operations section failed its checks (A.5). |
| `configuring kinetics: <message>` | `prepare` | The deck could not be attached to the solver (A.6). |
| `compiling kinetics: <message>` | `prepare` | The deck's rate laws could not be compiled (A.6). |
| `applying mesh roughness: <message>` | `prepare` | The mesh package's roughness values were refused (A.9.1). |
| `configuring derivatives: <message>` | `prepare` | `reaction_constants` or the derivative trace failed (A.3.8). |

### A.3.7 Stepping and checkpoints

These are raised during a step or by a host's checkpoint calls; under `fvqual run` a step failure
prints `workflow error: component '<id>' failed during update` and then the message as
`error [<id>]: <message>` (A.1).

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `update() called before prepare()` | `update` | A host called `update()` on an unprepared component. Call `prepare()` first. |
| `advancing the solver: <message>` | `update` | The solver, the recorded-inflow receiver or the live-inflow reader failed in the interval (A.4, A.9). |
| `air temperature input ignored: <message>` (warning) | `update` | The `air_temperature` input's values could not be applied to the columns (A.5.9); the air temperature is left as it was. |
| `checkpoint requires a prepared Updated or Done component` | `saveState` | A host asked for a checkpoint before preparation or after a failure. |
| `checkpoint token is invalid, released or belongs to another component` | `restoreState` | The token was not issued by this component, or was released. |
| `checkpoint token is invalid or already released` | `releaseState` | The token was released before or never issued. |

### A.3.8 Reaction constants and derivatives

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `reaction_constants names must exist in the deck and values must be finite` | `configureDifferentiation` (preparation; prefixed `configuring derivatives: `) | A `reaction_constants` key is not a constant of the deck (or there is no deck). Use the names of the deck's `[CONSTANTS]` section. |
| `missing differentiable species output` | `configureDifferentiation` | Internal: a traced species has no output. Report it. |
| `reaction_constants identifiers changed; reinitialize the component` | `applyReactionParameters` (step) | A host changed the set of names in `reaction_constants` after preparation. Change values only, or initialize again. |
| `reaction constant must be finite` | `applyReactionParameters` (step) | A host set a non-finite constant value. |
| `no supported most-recent FVQual step to differentiate` | `differential` (host call) | A Jacobian product was requested before any update, after a failed update or a checkpoint restore, or with `conditional_species_derivatives` = 0. |
| `state changed since linearization; run update again` | `differential` (host call) | The species state was changed after the last update. Update again before asking for products. |
| `invalid derivative result/seed role` | `differential` (host call) | A forward-mode result or a reverse-mode seed has a role other than Output or StateAfter. |
| `only initial species and kinetic constants are differentiated` | `differential` (host call) | A forward-mode seed or a reverse-mode result has a role other than StateBefore and is not the `reaction_constants` argument. |
| `item is not a declared differentiable FVQual species` | `differential` (host call) | An entry names an item that is not one of `differentiableOutputs()`. |
| `duplicate differential entry` | `differential` (host call) | The same item and role appear twice in the seeds or the results. |
| `nonfinite derivative seed` | `differential` (host call) | A seed value is NaN or infinite. |

The derivative trace's own conditions (`reactive trace needs at least one pollutant or MSX species`,
...) are in A.9.2. Chapter 5 (@ref fvq_engine_ch5_derivatives) describes the products.

## A.4 Recorded and Live Inflows {#fvq_engine_msg_inflows}

These messages concern `recorded_inflows` and `integrated_inflows` (Section 2.7,
@ref fvq_engine_ch2_inflows): the series file
([src/component/recordedinflowargument.cpp](../../../../src/component/recordedinflowargument.cpp)),
the live packet (`FVQualComponent::applyLiveInflow`) and the receiver that delivers both
([src/coupling/intervaltransfer.cpp](../../../../src/coupling/intervaltransfer.cpp)).

### A.4.1 Recorded inflow series file

Raised when the payload is read, and printed after
`composition failed: Component "<id>", argument "recorded_inflows": `.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `inflow argument needs exactly one file reference` | `RecordedInflowArgument::initialize` | The payload is an array, or an object with a `values` array, that does not hold exactly one string. |
| `recorded inflows require a local file reference` | `RecordedInflowArgument::load` | The reference has a URI scheme other than `file:`. |
| `unsupported inflow series schema or units` | `RecordedInflowArgument::load` | `schema` is not `fvqual.inflow-series/1.0`, or `units` is not exactly `{"time": "elapsed_s", "water": "m3", "heat": "J_relative_to_0_degC", "species": "kg"}`. |
| `inflow species require kg/m3 and finite nonnegative initial concentration` | `RecordedInflowArgument::load` | A `species` entry has units other than `kg/m3`, a negative `initial`, or an empty id. |
| `inflow intervals must be contiguous from zero with unique IDs` | `RecordedInflowArgument::load` | A frame id is empty or repeated, the first frame does not start at 0, a frame does not start at the previous frame's end, or a frame ends at or before its start. |
| `Recorded receiver column must be an integer index` | `RecordedInflowArgument::load` | An inflow's `column` is not an integer (for example 0.5 or "0"). |
| `invalid inflow column/water/heat/elevation` | `RecordedInflowArgument::load` | An inflow has a negative `column` or `volume_m3`. |
| `invalid species mass` | `RecordedInflowArgument::load` | A `species_mass_kg` value is negative, or nonzero while `volume_m3` is 0. |
| `water-associated heat requires water` | `RecordedInflowArgument::load` | `heat_j` is nonzero while `volume_m3` is 0. |
| `inflow series contains no intervals` | `RecordedInflowArgument::load` | `frames` is empty. |
| `recorded inflow interval '<id>', row <n>, declares no mass for species '<species>'; declare mass, including zero, for every incoming species` | `FVQualComponent::prepare` | A recorded inflow row omits a transported species from `species_mass_kg`. Declare it, with 0 for none. The `msg-inflow-species` case raises it. |
| `unknown inflow placement '<placement>'; use uniform, surface, bed, elevation or density-matched` | `RecordedInflowArgument::load` | An inflow's `placement` is not `uniform`, `surface`, `bed`, `elevation` or `density-matched`. |
| `[json.exception.out_of_range.403] key '<key>' not found` | `RecordedInflowArgument::load` | A required key (`schema`, `units`, `frames`, `id`, `start_s`, `end_s`, `inflows`, `column`, `volume_m3`, `heat_j`, a species' `units`) is missing. |

### A.4.2 Series against the configuration (validation)

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `inflow series horizon must equal the configured end time` | `configurationProblems` | The last frame's `end_s` differs from `duration_s` by more than 10⁻⁸ s. Make them equal. |
| `inflow column is outside the configured mesh` | `configurationProblems` | An inflow's `column` is not less than the number of columns; reported once per such inflow. |

### A.4.3 Live inflow input and packets

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `Integrated inflows need one String packet from a component declaring physical time` | `IntegratedInflowInput::canConsume` (connection) | The provider output is not a single string, belongs to a component without a physical clock, or is an adapted output. Wire the donor's packet output directly. |
| `Choose live integrated inflows or recorded inflows, not both` | `configurationProblems` (validation, preparation) | `recorded_inflows` is given and `integrated_inflows` is wired. Keep one. |
| `Donor and receiver must have the same physical epoch and exchange horizon` | `configurationProblems` (validation, preparation) | The donor's simulation period does not start at `epoch_julian_day` (within 10⁻¹⁰ day) or does not last `duration_s` (within 10⁻⁶ s). Align the donor's start and end with the receiver's. |
| `Live inflow donor is unavailable or failed` | `applyLiveInflow` (step) | The donor has no physical clock or its status is Failed. Find the donor's own error. |
| `Unsupported live transfer schema, ownership or units` | `applyLiveInflow` (step) | The packet's `schema` is not `hydrocouple.integrated-inflow/1.0`, its `ownership` is not `already_debited`, or its `units` differ from the four required pairs. |
| `Live transfer epoch differs from the receiver` | `applyLiveInflow` (step) | The packet's `epoch_julian_day` is not finite or differs from the receiver's by more than 10⁻¹⁰ day. |
| `Live transfer is outside the horizon or differs from the donor clock` | `applyLiveInflow` (step) | The packet's `end_s` is beyond `duration_s`, or the donor's current time is not epoch + `end_s` / 86400. Schedule the donor before the receiver. |
| `Live inflows must be an array` | `applyLiveInflow` (step) | The packet's `inflows` is not an array. |
| `Live receiver column must be an integer index` | `applyLiveInflow` (step) | A row's `column` is not an integer. |

A packet with a missing key fails with the JSON library's `key '<key>' not found` message, and an
unknown `placement` with `unknown inflow placement '<placement>'; use uniform, surface, bed, elevation or density-matched`; the donor's read failure is passed through.

### A.4.4 Delivery of an interval

Raised by `IntervalTransferReceiver::apply` during a step, for recorded and live intervals alike
(prefixed `advancing the solver: `; see A.1 for what `fvqual run` prints). A refused interval
leaves the receiver's state and ledger unchanged.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `transfer ID reused with different contents` | `IntervalTransferReceiver::apply` | An interval id that was already accepted arrives with different times or inflows. Give each interval a new id; resend an accepted interval only unchanged. |
| `transfer needs unique ID and interval starting at receiver time` | `IntervalTransferReceiver::apply` | The id is empty, the interval's length is not positive, or `start_s` differs from the receiver's current time by more than 10⁻⁸ s. |
| `invalid inflow column, amount or heat convention` | `IntervalTransferReceiver::apply` | A row's `column` is outside the mesh or its volume is negative (live packets reach this check unfiltered). |
| `unsupported inflow placement` | `IntervalTransferReceiver::apply` | A row carries the `selective-withdrawal` placement, which only withdrawals use; the readers refuse it before this point. |
| `water-associated heat requires positive water volume` | `IntervalTransferReceiver::apply` | A row has heat with no water. |
| `receiver has no temperature species` | `IntervalTransferReceiver::apply` | Internal: the receiver carries no temperature. Report it. |
| `inflow discharge or temperature overflows` | `IntervalTransferReceiver::apply` | Volume over interval length, or heat over volume, is not finite (an interval of almost zero length). |
| `invalid species identity or mass` | `IntervalTransferReceiver::apply` | A `species_mass_kg` key is not a species of the receiver, or its mass is negative, or nonzero with no water. |
| `species transfer requires a transported species, not temperature, age or a benthic store: '<id>'` | `IntervalTransferReceiver::apply` | A `species_mass_kg` key names temperature, age or a benthic species. Inflows carry heat in `heat_j`; benthic stores are not transported. |
| `recorded and live inflows deliver kilograms, which cannot be converted to species '<id>' in '<units>'; declare it in kg/m3, g/m3, mg/L, mg/m3 or ug/L` | `FVQualComponent::prepare` (recorded inflows when the composition loads, live inflows when it is prepared); `IntervalTransferReceiver::apply` | A transported species is declared in units other than the five concentration units a mass can be converted to (for example `NTU`). Declare it in one of them, or remove the inflows. The `msg-inflow-units` case runs it. |
| `inflow concentration overflows` | `IntervalTransferReceiver::apply` | Mass over volume is not finite. |
| `declare mass, including zero, for every incoming species` | `IntervalTransferReceiver::apply` | A live inflow row leaves out a transported species of the receiver (recorded rows are checked when the composition loads). List every species of the deck, the series and `conservative_species` in `species_mass_kg`, with 0 where it carries none. |
| `transfer totals overflow` | `IntervalTransferReceiver::apply` | The interval's total water or heat is not finite. |
| `species transfer total overflows: <id>` | `IntervalTransferReceiver::apply` | The interval's total mass of a species is not finite. |
| `<message>; interval rolled back` | `IntervalTransferReceiver::apply` | The solver failed inside the interval with `<message>` (A.9); the state of the interval's start was restored. |
| `<message>; rollback failed: <restore message>` | `IntervalTransferReceiver::apply` | The solver failed and the restore failed too; the component's state is not usable. Report it. |

## A.5 Operations Configuration {#fvq_engine_msg_operations}

These messages come from the six operations sections (`meteorology`, `sources`, `structures`,
`outlet_groups`, `internal_transfers`, `open_boundaries`; @ref fvq_engine_ch2_operations "Section 2.5" and
@ref fvq_engine_ch2_forcing "Section 2.4"). `Forcing::configureOperations` reads the `value` of every
section at once, in the order meteorology, sources, structures, outlet groups, internal transfers,
open boundaries, and stops at the first problem. The component calls it from `FVQualComponent::prepare`
and prefixes its message with `configuring reservoir operations: `. Because the component also runs
that preparation on a validation copy while it initializes, `fvqual run` reports these problems
before the first step:

```text
composition failed: Component "<id>" failed to reach Initialized after initialize()
  - Argument initialization failed: configuring reservoir operations: <message>
```

Problems with the wrapper around a section (`schema`, `section`, the shape of `value`) are argument
errors of A.3. A required key that is missing or has the wrong JSON type gives the JSON library's
own text in place of `<message>`, for example `[json.exception.out_of_range.403] key 'id' not found`
or `[json.exception.type_error.302] type must be string, but is number`. The required keys are `id`
on every row, `type` on structures and open boundaries, `ports` on outlet groups, `node_pairs` on
open boundaries, and every scheduled field in every schedule record. JSON text cannot carry a
non-finite number: a literal such as `1e999` fails while the document is read
(`composition failed: JSON parse error: [json.exception.out_of_range.406] number overflow parsing '1e999'`),
so the "must be finite" checks below guard only programmatic callers. Through the C ABI,
`fvq_sim_configure_json` and `fvq_sim_initialize` return `FVQ_ERR_INVALID_ARGUMENT` with the bare
message in `fvq_last_error()`. The setter messages of A.5.4 to A.5.7 that are marked "during a step"
come from `InternalModeSolver::advance`; under `fvqual run` they print after
`workflow error: component '<id>' failed during update` as
`error [<id>]: advancing the solver: <message>`, and through the C ABI
`fvq_sim_advance` returns `FVQ_ERR_INVALID_ARGUMENT` with the bare text.

### A.5.1 Rows, keys and common fields

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `operation must be an object` | `src/forcing/operationsconfiguration.cpp`, `keys()` | A row of a section, the `meteorology` object, its `coefficients` or `values` object, a weather record, or (C ABI) the configuration document itself is not a JSON object. Write each row as `{...}`. |
| `unknown operation field: <name>` | `src/forcing/operationsconfiguration.cpp`, `keys()` | A row carries a key its section does not read (a misspelling such as `discharge_m3s`, or a key of another section). Through the C ABI the top level may hold only the six section names. Remove or correct the key; Section 2.5 lists the keys of each row. |
| `<key> requires a number` | `src/forcing/operationsconfiguration.cpp`, `number()` | A numeric key holds a string, boolean, array or object. Give a JSON number. |
| `<key> must be finite` | `src/forcing/operationsconfiguration.cpp`, `number()` | A numeric key is infinite or NaN. Unreachable from JSON text (see the lead); a programmatic caller must pass finite values. |
| `<key> must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A key of `meteorology.coefficients` is negative. Every coefficient is a magnitude; give zero or a positive value. |
| `<key> requires a zero-based column index` | `src/forcing/operationsconfiguration.cpp`, `column()` | `column`, `from_column` or `to_column` is missing or is not an integer (a value such as `1.0` or `"1"` is refused). Give the zero-based face index of the mesh. |
| `<key> is outside the reservoir mesh` | `src/forcing/operationsconfiguration.cpp`, `column()` | The column index is negative or not less than the number of mesh faces. Face indices run from 0 to faces - 1 in the order of the mesh (generated basin: one face per column along its length). |
| `unknown placement: <name>` | `src/forcing/operationsconfiguration.cpp`, `placement()` | `placement`, `from_placement` or `to_placement` is not one of `uniform`, `surface`, `bed`, `elevation`, `density-matched`, `selective-withdrawal` (spelled exactly, lower case). |
| `operation IDs must be nonempty and unique: <id>` | `src/forcing/operationsconfiguration.cpp`, `identifier()` | A row's `id` is the empty string, or the same `id` is used twice. Identifiers share one namespace across all six sections, so a source and a structure cannot both be called `outlet`. |
| `concentrations require a species/value object in registered units` | `src/forcing/operationsconfiguration.cpp`, `concentrations()` | `concentrations` on a source, structure or open boundary is not an object. Write `{"<species>": <value>, ...}` in the species' own units. |
| `unregistered concentration: <id>` | `src/forcing/operationsconfiguration.cpp`, `concentrations()` | A key of `concentrations` names no registered species, or names the temperature species. Register the species (`conservative_species`, the reaction deck or the recorded-inflow file) with the same spelling; give temperature with `temperature_c`. |
| `inflow concentrations must be transported species` | `src/forcing/operationsconfiguration.cpp`, `concentrations()` | The species is benthic (declared `BENTHIC` in the deck), so water cannot carry it. Remove it from `concentrations`. |
| `concentrations must be finite and nonnegative` | `src/forcing/operationsconfiguration.cpp`, `concentrations()` | A concentration value is not a number or is negative. |
| `<key> must be an array` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | Through the C ABI only: a section other than `meteorology` is not an array. The component checks the same shape earlier (A.3). |
| `operations must be installed once before advancing` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | The solver has already advanced or already holds sources or open boundaries. The component and the C ABI always configure a fresh solver, so only a C++ embedder that calls `Forcing::configureOperations` twice sees it. |

### A.5.2 Schedules

A `schedule` is an array of records; each record holds `time_s` and the fields it changes, and the
values hold from their time until the next record (Section 2.5).

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `schedule records must be an array` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | `schedule` (or the `records` of a schedule object) is not an array. |
| `schedule has no records` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | The schedule array is empty. Give at least one record, the first at `time_s` 0, or remove `schedule`. |
| `schedule record must be an object` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | An element of `schedule` is not an object. |
| `unsupported scheduled control: <name>` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | A record holds a key that this row type cannot schedule. Sources schedule `discharge_m3_s`, `temperature_c` and `concentrations`; structures `opening`, `tailwater_elevation_m` and `scheduled_discharge_m3_s`; outlet groups `demand_m3_s` and `target_temperature_c`; internal transfers `discharge_m3_s`; open boundaries `specific_discharge_m2_s`, `stage_m`, `temperature_c` and `concentrations`. |
| `schedule times must increase from zero in elapsed seconds` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | The first record's `time_s` is not 0, a later `time_s` does not exceed the one before, or a record has no `time_s`. Times are seconds since the start of the run, strictly increasing. |
| `scheduled values must be finite numbers` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | A scheduled value is not a finite JSON number. A record that omits a field another record of the schedule gives fails with `schedule of '<id>' record <n> lacks <key>`. |
| `opening must be in [0,1]` | `src/forcing/operationsconfiguration.cpp`, `schedule()` and `Forcing::configureOperations` | A structure `opening`, static or scheduled, is below 0 or above 1. An opening is the open fraction of the gate. |
| `schedule of '<id>' record <n> lacks <key>` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | Record `n` (zero-based) of the row's schedule omits a field that another record of the same schedule gives. Every record carries every scheduled field; for `concentrations` the text also names the species missing from the record. |
| `scheduled magnitude/concentration must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | A scheduled structure `scheduled_discharge_m3_s`, outlet group `demand_m3_s`, transfer `discharge_m3_s` or species concentration is negative. Direction comes from the structure type or the transfer's columns, never from the sign of a schedule. |
| `schedule concentrations must be an object` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | The first record's `concentrations` is not an object. |
| `unregistered scheduled species: <id>` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | A species in the first record's `concentrations` is not registered, is temperature, or is benthic. Schedule temperature with `temperature_c`. |
| `each schedule row must contain the same species` | `src/forcing/operationsconfiguration.cpp`, `schedule()` | A record's `concentrations` holds a different number of species from the first record. List the same species in every record. A record that keeps the count but swaps a species fails with `key '<id>' not found`. |

### A.5.3 Meteorology

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `meteorology requires temperature` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | Through the C ABI only: the simulation has no temperature species. Call `fvq_sim_add_temperature` before configuring weather. The component always registers temperature. |
| `solar attenuation must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `solar_attenuation_m_inv` is negative. It is a light extinction coefficient in 1/m (default 0.45). |
| `radiation fractions must be in [0,1]` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `coefficients.surface_absorption`, `water_emissivity` or `longwave_reflection` exceeds 1. |
| `invalid meteorology heights, density or psychrometric coefficient` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | One of: `wind_roughness_m` is not positive; `wind_height_m` or `evaporation_height_m` does not exceed `wind_roughness_m`; `psychrometric_pa_k` or `air_density_kg_m3` is not positive. |
| `meteorology array must match reservoir column count` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | A weather field given as an array has a length other than the number of mesh faces. Give one value per face in face order, or one number for the whole mesh. |
| `weather values must be finite` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | A weather value is infinite or NaN. Unreachable from JSON text (see the lead). |
| `wind and shortwave must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | `wind_speed_m_s` or `shortwave_w_m2` is negative. Wind direction goes in `wind_towards_rad`, not in the sign of the speed. |
| `cloud and albedo must be fractions` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | `cloud_fraction` or `albedo` is outside [0, 1]. Give fractions, not percentages. |
| `pressure must be positive` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | `pressure_pa` is zero or negative. It is in pascals (about 101325 at sea level). |
| `temperature must exceed absolute zero` | `src/forcing/operationsconfiguration.cpp`, `weatherFields()` | `air_temperature_c` or `dew_point_c` is at or below -273.15. Both are in degrees Celsius. |
| `meteorology records must be an array` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `records` is present but is not an array. |
| `meteorology records are empty` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `records` is an empty array. Give at least one record, or remove `records` and use `values`. |
| `weather records must increase from time_s = 0` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | The first record's `time_s` is not 0, a later one does not exceed the one before, or a record has no `time_s`. |

### A.5.4 Sources

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `invalid withdrawal width/angle` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A source's `width_m` is negative, or its `withdrawal_angle_rad` is zero or negative (default pi). |
| `scheduled discharge contradicts placement` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A `selective-withdrawal` source schedules a positive `discharge_m3_s`, or a `density-matched` source schedules a negative one. Withdrawals are negative, inflows positive. |
| `source '<id>' can add water, so it needs temperature_c` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A source that can add water (a positive `discharge_m3_s`, `density-matched` placement, or a scheduled discharge that turns positive) gives no `temperature_c`, in the row or in its schedule. Give the inflow's temperature. |
| `selective withdrawal describes an outflow; use "density-matched" placement for an inflow that finds its own level` | `src/forcing/sources.cpp`, `SourceSet::add` | A `selective-withdrawal` source has a positive `discharge_m3_s`. Make the discharge negative, or use `placement` `density-matched` for an inflow (the message names the C++ enumerator; the JSON value is `density-matched`). |
| `density-matched placement describes an inflow; use "selective-withdrawal" placement for an outflow` | `src/forcing/sources.cpp`, `SourceSet::add` | A `density-matched` source has a negative `discharge_m3_s`. Make it positive, or use `placement` `selective-withdrawal` for a withdrawal. |
| `source column index must be non-negative` | `src/forcing/sources.cpp`, `SourceSet::add` | Unreachable from JSON (the column check of A.5.1 comes first); a C++ caller passed a negative column. |
| `source discharge must be finite` | `src/forcing/sources.cpp`, `SourceSet::add`, `SourceSet::setDischarge` | A non-finite discharge from a C++ caller; JSON input cannot carry one. |
| `a selective withdrawal cannot be given a positive discharge` | `src/forcing/sources.cpp`, `SourceSet::setDischarge` | During a step: a schedule or controller set a positive rate on a selective-withdrawal source. The configuration checks of this section prevent it for JSON schedules; it signals a C++ caller. |
| `a density-matched inflow cannot be given a negative discharge` | `src/forcing/sources.cpp`, `SourceSet::setDischarge` | During a step: a structure with `placement` `density-matched` releases water (every weir, orifice and pipe, and a pump with negative `capacity_m3_s`), so its source receives a negative rate. The configuration accepts the row because a structure's source starts at zero discharge. Give outlet works a withdrawal placement (`selective-withdrawal`, the default, or `uniform`, `surface`, `bed`, `elevation`). |
| `source index is out of range` | `src/forcing/sources.cpp`, `SourceSet::setDischarge`, `SourceSet::setInflowValue` | Internal: an operation control or a coupling link names a source that does not exist. Report it with the case. |
| `source index <index> is out of range` | `src/forcing/sources.cpp`, `SourceSet::setPlacement` | Internal, as above. |

### A.5.5 Structures

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `unknown structure type` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `type` is not `weir`, `orifice`, `pipe` or `pump`. A `type` that is not a string gives the JSON library's type error. |
| `a structure's start and stop elevations must be given together` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A structure gives `start_elevation_m` without `stop_elevation_m`, or the reverse. Level control applies to every structure type, not only pumps; give both or neither. |
| `outlet width must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `outlet_width_m` is negative. |
| `a weir needs a positive crest length` | `src/forcing/structures.cpp`, `StructureSet::add` | A `weir` has `width_m` zero, negative or omitted (default 0). `width_m` is the crest length in m. |
| `an orifice or pipe needs a positive flow area` | `src/forcing/structures.cpp`, `StructureSet::add` | An `orifice` or `pipe` has `area_m2` zero, negative or omitted (default 0). |
| `a pump needs a non-zero capacity` | `src/forcing/structures.cpp`, `StructureSet::add` | A `pump` has `capacity_m3_s` 0 or omitted. A positive capacity pumps water in; a negative one pumps it out. |
| `pump '<id>' adds water, so it needs temperature_c` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A `pump` with a positive `capacity_m3_s` pumps water in and gives no `temperature_c`. Give the pumped water's temperature on the row; a structure's schedule cannot set it. |
| `structure '<id>' releases water, so it cannot use "density-matched" placement; use "selective-withdrawal", "uniform", "surface", "bed" or "elevation"` | `src/forcing/structures.cpp`, `StructureSet::add` | A weir, orifice, pipe or negative-capacity pump has `"placement": "density-matched"`, which describes an inflow. Choose an outflow placement. |
| `the stop elevation must not exceed the start elevation, or the deadband is inverted and the structure would chatter` | `src/forcing/structures.cpp`, `StructureSet::add` | `stop_elevation_m` is above `start_elevation_m`. The structure starts when the water surface reaches the start level and stops when it falls to the stop level, so the stop level must be the lower one. |
| `structure column index must be non-negative` | `src/forcing/structures.cpp`, `StructureSet::add` | Unreachable from JSON (A.5.1 checks the column first); a C++ caller passed a negative column. |
| `gate opening must lie in [0, 1]` | `src/forcing/structures.cpp`, `StructureSet::setOpening` | During a step, from a C++ caller: an opening outside [0, 1]. JSON schedules are checked earlier (`opening must be in [0,1]`). A static `opening` on the row is not checked; the rating clamps it to [0, 1]. |
| `a scheduled release is a magnitude and cannot be negative; direction is a property of the structure, not the schedule` | `src/forcing/structures.cpp`, `StructureSet::setSchedule` | During a step, from a C++ caller or an outlet group: a negative scheduled release. JSON schedules are checked earlier (A.5.2). |
| `structure index is out of range` | `src/forcing/structures.cpp`, `StructureSet::setOpening`, `setTailwater`, `setSchedule`, `clearSchedule` | Internal: a control names a structure that does not exist. Report it with the case. |
| `structure '<id>' references a column that does not exist in this mesh` | `src/forcing/structures.cpp`, `StructureSet::update` | During a step: the structure's column is not less than the number of columns the solver has. The configuration checks the column against the mesh, so it signals a C++ caller that installed structures on another mesh. |

### A.5.6 Outlet groups

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `temperature blending requires temperature` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | Through the C ABI only: an outlet group blends (`blend` defaults to true) in a simulation without a temperature species. Add temperature or set `"blend": false`. |
| `outlet group needs named structure ports` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `ports` is not an array or is empty. List the `id` of at least one structure. |
| `unknown outlet port: <id>` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A port names no row of `structures`. Ports refer to structure `id` values, not to sources or column numbers. |
| `a port may belong to only one group` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | A structure is listed in two groups, or twice in one group. |
| `an outlet group's demand is a magnitude and cannot be negative` | `src/forcing/outletgroups.cpp`, `OutletGroupSet::add`, `OutletGroupSet::setDemand` | `demand_m3_s` is negative (from `setDemand`: a negative demand from a C++ caller; JSON schedules are checked earlier). The group always releases. |
| `an outlet group needs at least one port` | `src/forcing/outletgroups.cpp`, `OutletGroupSet::add` | Unreachable from JSON (`outlet group needs named structure ports` comes first); a C++ caller passed no ports. |
| `outlet group '<id>' references a structure that does not exist` | `src/forcing/outletgroups.cpp`, `OutletGroupSet::add` | Unreachable from JSON (`unknown outlet port` comes first); a C++ caller passed a structure index out of range. |
| `outlet group '<id>' lists the same port twice` | `src/forcing/outletgroups.cpp`, `OutletGroupSet::add` | Unreachable from JSON (`a port may belong to only one group` comes first); a C++ caller repeated a port. |
| `outlet group index is out of range` | `src/forcing/outletgroups.cpp`, `OutletGroupSet::setDemand`, `OutletGroupSet::setTarget` | Internal: a control names a group that does not exist. |

### A.5.7 Internal transfers

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `internal transfer must connect different columns` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `from_column` equals `to_column`. |
| `invalid transfer placement or width` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `width_m` is negative, `from_placement` is `density-matched` (the intake withdraws), or `to_placement` is `selective-withdrawal` (the outfall discharges). |
| `a transfer rate is a magnitude; reverse the columns to reverse the direction` | `src/forcing/transfers.cpp`, `TransferSet::add`, `TransferSet::setDischarge` | `discharge_m3_s` is negative. Give the rate as a positive number and swap `from_column` and `to_column` to move water the other way. From `setDischarge` it signals a C++ caller (JSON schedules are checked earlier). |
| `transfer column indices must be non-negative` | `src/forcing/transfers.cpp`, `TransferSet::add` | Unreachable from JSON (A.5.1 checks both columns first); a C++ caller passed a negative column. |
| `transfer '<id>' moves water from a column to itself, which does nothing but cycle it through the intake` | `src/forcing/transfers.cpp`, `TransferSet::add` | Unreachable from JSON (`internal transfer must connect different columns` comes first); a C++ caller passed equal columns. |
| `transfer index is out of range` | `src/forcing/transfers.cpp`, `TransferSet::setDischarge` | Internal: a control names a transfer that does not exist. |

### A.5.8 Open boundaries

An open-boundary row is also checked by the barotropic solver (`BarotropicSolver::addBoundary`) and
bound to the internal mode (`InternalModeSolver::bindOpenBoundaries`, `setBoundaryValue`); their
messages are listed with the hydrodynamic solvers in A.9.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `unknown boundary type` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `type` is not `inflow`, `stage`, `transmissive` or `wall`. |
| `boundary depth must be nonnegative` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `supercritical_depth_m` is negative. |
| `boundary needs zero-based endpoint node pairs` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | `node_pairs` is not an array or is empty. Give one `[node, node]` pair per boundary edge. |
| `boundary node pair needs two integer indices` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | An element of `node_pairs` is not an array of exactly two integers. Node indices are zero-based in mesh node order. |
| `boundary pair is not an exterior reservoir edge` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | The two nodes do not form a mesh edge, or the edge lies between two faces. Pick the endpoints of an edge on the outer boundary; `fvqual inspect-mesh` reports the edges, and node numbers in a 2DM file start at 1, not 0. |
| `boundary edge assigned more than once` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | The same edge appears twice, in one row or in two rows. Each exterior edge belongs to at most one boundary. |
| `boundary temperature requires temperature` | `src/forcing/operationsconfiguration.cpp`, `Forcing::configureOperations` | Through the C ABI only: a row gives `temperature_c` in a simulation without a temperature species. |

### A.5.9 Per-column forcing fields

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `forcing field: the mesh reports no columns` | `src/forcing/forcingfield.cpp`, `ForcingField::setPerColumn` | Internal: a per-column field was set before the mesh had faces. |
| `forcing field: given <n> values for <columns> columns` | `src/forcing/forcingfield.cpp`, `ForcingField::setPerColumn` | A per-column field has the wrong length. From the operations sections the length check of A.5.3 comes first. From a wired `air_temperature` input the component reports it as the warning `air temperature input ignored: <message>` (A.3) and keeps the previous air temperature. |

## A.6 Reaction Deck and Kinetics {#fvq_engine_msg_kinetics}

The reaction deck (@ref fvq_engine_ch2_reaction_deck "Section 2.6") is read in three passes, and each
pass reports with its own prefix. The component parses the deck (`kinetics_file` or `reaction_deck`)
and registers its species while it initializes; parse messages begin with the deck's origin and line
number. It then configures the network in `FVQualComponent::prepare` (`configuring kinetics: `) and
compiles it (`compiling kinetics: `); the validation copy runs that preparation during
initialization too. Under `fvqual run` every message of A.6.1 to A.6.3 therefore appears after
`composition failed: Component "<id>" failed to reach Initialized after initialize()` as one of

```text
  - Argument initialization failed: <origin>:<line>: <message>
  - Argument initialization failed: configuring kinetics: <message>
  - Argument initialization failed: compiling kinetics: <message>
```

where `<origin>` in a parse message is the resolved path of `kinetics_file` or the word
`reaction_deck` for an inline deck, and `<line>` counts every line of the deck from 1, comments and
blank lines included (an inline deck's lines are separated by `\n` in the JSON string). Through the
C ABI, `fvq_sim_configure_json` and `fvq_sim_initialize` return `FVQ_ERR_SPECIES` with the bare
message. The integration messages of A.6.4 occur during a step (see the lead of A.5 for how a step
failure reaches the user), and the derivative messages of A.6.6 are returned by the component's
`jvp()` and `vjp()` and by the C ABI trace functions (`FVQ_ERR_INVALID_ARGUMENT`).

### A.6.1 Deck syntax

Each message here is printed as `<origin>:<line>: <message>`.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `section header '<text>' is not closed` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A line starts with `[` but does not end with `]` (after the `;` comment is removed). |
| `unknown section '<NAME>'` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | The header is not `[SPECIES]`, `[CONSTANTS]`, `[RATES]`, `[SETTLING]` or `[LIGHT]` (case does not matter; the message shows the name upper-cased). |
| `content before any section header` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A data line comes before the first section header. Start the deck with a header; comment lines may precede it. |
| `a species needs an id, units and initial value` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[SPECIES]` line has fewer than three fields. |
| `a species takes at most four fields` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[SPECIES]` line has more than four fields. Units and identifiers cannot contain spaces. |
| `'<word>' is not a species qualifier; expected BENTHIC` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | The fourth field of a `[SPECIES]` line is not `BENTHIC` (any case). |
| `benthic species '<id>' is mass per unit area, but '<units>' is a concentration; use an areal unit such as g/m2 or kg/m2` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `BENTHIC` line declares `kg/m3`, `mg/L`, `g/m3`, `ug/L` or `mg/m3`. A bed store is mass per unit area: declare it in `g/m2` or `kg/m2`. |
| `species '<id>' is declared twice` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | Two `[SPECIES]` lines share an id (case-sensitive). |
| `a constant needs a name and a value, with no spaces inside the value` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[CONSTANTS]` line does not have exactly two fields. Write an expression value without spaces (`0.23/86400`). |
| `a rate law needs a species, a scope and an expression` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[RATES]` line has fewer than three fields. The scope is required. |
| `'<word>' is not a scope; expected WATER, SURFACE or BED` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | The second field of a `[RATES]` line is not a scope (any case). |
| `rate law for '<id>' is empty` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | Unreachable: a line with three fields always has a non-empty expression. |
| `a settling entry needs a species and a velocity, and optionally a benthic receiver` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[SETTLING]` line has fewer than two or more than three fields. |
| `a light entry needs a species and an attenuation` | `src/kinetics/reactionfile.cpp`, `ReactionFile::parse` | A `[LIGHT]` line does not have exactly two fields. |
| `'<text>' is not a number or arithmetic expression` | `src/kinetics/reactionfile.cpp`, `evaluateNumber()` | An initial value, constant, velocity or attenuation does not parse as a number or arithmetic expression. |
| `'<text>' refers to '<name>', but a numeric field cannot use variables` | `src/kinetics/reactionfile.cpp`, `evaluateNumber()` | A numeric field names a variable (a constant, species or other word). Numeric fields take numbers and operators only; a rate law is the place for names. |
| `cannot open reaction file '<path>'` | `src/kinetics/reactionfile.cpp`, `ReactionFile::read` | C++ API only: the file named to `ReactionFile::read` cannot be opened. The component reads `kinetics_file` through the SDK instead, which reports `Cannot open file: <path>` (A.3). |

### A.6.2 Species, settling and light references

These come from `ReactionFile::configure` (prefix `configuring kinetics: `), except the registry
messages, which come from species registration during initialization (no prefix; A.7.1).

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `settling refers to species '<id>', which is not registered` | `src/kinetics/reactionfile.cpp`, `ReactionFile::configure` | A `[SETTLING]` species is neither declared in the deck nor registered by another input. |
| `settling refers to benthic species '<id>', which is not registered` | `src/kinetics/reactionfile.cpp`, `ReactionFile::configure` | The third field (the receiver) of a `[SETTLING]` line names no registered species. Declare it in `[SPECIES]` with `BENTHIC`. |
| `light attenuation refers to species '<id>', which is not registered` | `src/kinetics/reactionfile.cpp`, `ReactionFile::configure` | A `[LIGHT]` species is not registered. |
| `specific attenuation must be non-negative` | `src/kinetics/lightfield.cpp`, `LightField::setSpecificAttenuation` | A `[LIGHT]` attenuation is negative; a constituent cannot add light. |
| `species index <index> is out of range for the light field` | `src/kinetics/lightfield.cpp`, `LightField::setSpecificAttenuation` | Internal: the configure step resolves the species first. |

The settling checks of `SettlingSet` (velocity sign, benthic sources and receivers) are listed in A.7.2.

### A.6.3 Constants and rate laws

`addConstant` and `addRate` messages carry `configuring kinetics: `, `compile` messages carry
`compiling kinetics: `.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `constant '<name>' is already defined` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::addConstant` | Two `[CONSTANTS]` lines share a name (the parser does not check this; configuration does). |
| `a constant needs a name` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::addConstant` | Unreachable from a deck; a C++ caller passed an empty name. |
| `species '<id>' already has a rate law in this scope` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::addRate` | Two `[RATES]` lines give the same species the same scope. Sum the terms into one expression; laws in different scopes add. |
| `rate law for '<id>' is not a valid expression: <expression>` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::addRate` | The expression does not parse (a dangling operator, unbalanced parentheses, an unknown function, a character outside the language such as `%` or `$`, or a number that does not read whole such as `1..2`). |
| `reaction integration failed in <n> of <m> cells (first: cell <c>): <k> produced a non-finite rate (NaN or infinity); check the rate laws for operations undefined at the state reached` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | A rate law became NaN or infinite in those cells, for example `(0 - 1) ^ 0.5` or `asin` of a value outside [−1, 1]. The failed cells keep their pre-reaction values and the step fails (in a composition after `advancing the solver: `). Guard the arguments, for example `max(x, 0) ^ 0.5`. |
| `reaction integration failed in <n> of <m> cells (first: cell <c>): the adaptive integrator did not reach the tolerance within its step limit; the network may be too stiff for the time step` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | The integration underflowed or needed more than 10,000 steps in those cells, usually because a rate is fast against the time step (\f$k\,\Delta t\f$ beyond a few times 10⁴). Write fast equilibria as algebraic partitions, or shorten `coupling_interval_s` or `maximum_time_step_s`. |
| `a rate law needs a species` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::addRate` | Unreachable from a deck; a C++ caller passed an empty species id. |
| `species '<name>' collides with a reserved derived-field name` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | A registered species is named `__LIGHT__`, `__DEPTH__` or `__THICKNESS__` (in any case), the names rate laws use for the light, depth and layer-thickness fields. Rename the species. |
| `constant '<name>' collides with a species of the same name` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | A constant has the name of a registered species or of a derived field. Rename the constant. |
| `constant '<name>' collides with '<other>' (rate-law names are matched without regard to case)` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | A constant's name differs only in case from a species, a derived-field name or an earlier constant. Rename one of them. |
| `species '<a>' and '<b>' differ only in case (rate-law names are matched without regard to case)` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | Two registered species ids differ only in case, so a rate law could reach only the first. Rename one. |
| `rate law refers to species '<id>', which is not registered` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | The first field of a `[RATES]` line names no registered species. |
| `a benthic inventory rate cannot be surface-scoped` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | A `BENTHIC` species has a `SURFACE` law. Benthic species exist only in bed cells; use `BED` or `WATER`. |
| `rate law for '<id>' writes species '<species>', but '-' in a rate law is subtraction; rename the species (for example '<species with _>')` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | The law for `<id>` writes a hyphenated species id as a name. A rate law reads `NO3-N` as `NO3 - N`, so the species cannot be read there. Rename the species, for example to `NO3_N`; a hyphenated species may still be a law's target. |
| `rate law for '<id>' refers to <n> name(s) that are neither a species, a derived field, nor a constant: <expression>` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::compile` | The expression uses names that resolve to nothing (a misspelled species or a constant not declared in `[CONSTANTS]`). Names are matched without regard to case. |
| `reaction constant must exist and have a finite value` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::setConstant` | Through `fvq_sim_set_reaction_constant`: the name is not a deck constant, or the value is not finite. The component checks `reaction_constants` itself first (A.3). |

### A.6.4 Reaction integration

These are checks on what the solver hands the network in each step; the solver supplies every field,
so they signal an internal error or a C++ caller that integrates the network directly.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `the reaction network must be compiled before it is integrated` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | The network has rate laws but `compile` was not called (the solver refuses earlier with its own message, A.9). |
| `reaction interval must be positive` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | A zero or negative step was passed. |
| `scoped reaction area/volume fields must cover all cells with finite non-negative values` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | A surface or bed area-per-volume field is shorter than the cell count or holds a negative or non-finite value. |
| `a rate law is bed- or surface-scoped but the cell-position flags cover <n> of <cells> cells` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | The cell-position flags are shorter than the cell count. |
| `a rate law references <field> but that field was not supplied` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | A law uses `__LIGHT__`, `__DEPTH__` or `__THICKNESS__` and the caller passed no such field. |
| `the <field> field covers <n> cells but <cells> were asked for` | `src/kinetics/reactionnetwork.cpp`, `ReactionNetwork::integrate` | The derived field is shorter than the cell count. |

### A.6.5 Built-in templates (C++ API)

The constituent templates of `include/fvqual/kinetics/templates.h` are used only by C++ programs
(and FVQual's tests); no composition argument or C ABI call reaches them. Their parameters are per
day.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `the surface contact timescale must be positive` | `src/kinetics/templates.cpp`, `WaterAgeTemplate::configure` | `surfaceContactTime` (days) is zero or negative. |
| `a constituent needs an id` | `src/kinetics/templates.cpp`, `FirstOrderDecayTemplate::registerSpecies`, `addConstituent()` | A template species id is empty. |
| `decay and settling rates must be non-negative` | `src/kinetics/templates.cpp`, `FirstOrderDecayTemplate::configure` | `decayRatePerDay` or `settlingVelocityPerDay` is negative. |
| `constituent '<id>' is not registered` | `src/kinetics/templates.cpp`, `FirstOrderDecayTemplate::configure` | `configure` ran on a solver whose registry did not receive `registerSpecies`. Register, allocate, then configure. |
| `benthic species '<id>' is not registered` | `src/kinetics/templates.cpp`, `FirstOrderDecayTemplate::configure`, `DissolvedOxygenTemplate::configure` | As above, for the benthic receiver. |
| `rate coefficients must be non-negative` | `src/kinetics/templates.cpp`, `DissolvedOxygenTemplate::configure` | A saturation, reaeration, oxygen demand, decay, nitrification or algal rate is negative. |
| `half-saturation constants must be positive` | `src/kinetics/templates.cpp`, `DissolvedOxygenTemplate::configure` | With algae on, the light half-saturation (or, with nutrients on, the nitrogen or phosphorus half-saturation) is zero or negative. |
| `algal species '<id>' is not registered` | `src/kinetics/templates.cpp`, `DissolvedOxygenTemplate::configure` | As for `constituent ... is not registered`, for the algae species. |

### A.6.6 Reaction derivatives

These arise only with `conditional_species_derivatives` set to 1 (component) or with reactive
traces through the C ABI (`fvq_sim_begin_reactive_trace` and the `fvq_reactive_trace_*` functions).
The component returns them from `jvp()` and `vjp()`; the C ABI returns `FVQ_ERR_INVALID_ARGUMENT`.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `reaction derivative refused near <name> branch` | `src/kinetics/reactiontrace.cpp`, `boundary()` | The recorded state lies within a relative 1e-10 of a point where the rate law or the adaptive step controller is not differentiable, so no derivative exists there. `<name>` is `division`, `absolute value`, `square root`, `logarithm`, `sign`, `step` or `min/max` for an expression kink, or `adaptive final-step clipping`, `adaptive acceptance`, `adaptive shrink limit` or `adaptive growth` for a step-controller decision. Differentiate a step whose state is away from the kink (for example a species not exactly zero inside `abs` or `sqrt`), or write the law with a smooth function. |
| `reaction derivative refused near an adaptive scaling/max-error branch` | `src/kinetics/reactiontrace.cpp`, `integrateLocal()` | The step controller's error measure was decided by a species at exactly zero or by two tied species. As above. |
| `zero reaction denominator` | `src/kinetics/reactiontrace.cpp`, `expression()` | A rate law divides by a constant zero in the recorded state. |
| `negative reaction square root` | `src/kinetics/reactiontrace.cpp`, `expression()` | `sqrt` of a negative value in the recorded state. |
| `nonpositive reaction logarithm` | `src/kinetics/reactiontrace.cpp`, `expression()` | `log` of zero or a negative value in the recorded state. |
| `reaction expression function is not qualified for differentiation` | `src/kinetics/reactiontrace.cpp`, `expression()` | The law uses `cot`, `sinh`, `cosh`, `tanh`, `coth`, `log10` or `acot`, which the derivative code does not implement. Rewrite the law with `exp`, `log`, `sin`, `cos`, `tan`, `asin`, `acos` or `atan`. |
| `invalid derivative expression stack` | `src/kinetics/reactiontrace.cpp`, `expression()` | Internal: a compiled expression is malformed. Report it with the deck. |
| `invalid binary expression` | `src/kinetics/reactiontrace.cpp`, `expression()` | Internal, as above. |
| `invalid derivative expression result` | `src/kinetics/reactiontrace.cpp`, `expression()` | Internal, as above. |
| `reaction derivative trial-step limit` | `src/kinetics/reactiontrace.cpp`, `integrateLocal()` | The replayed integration rejected 10,000 trial steps in one step. The kinetics are too stiff for the step; shorten `coupling_interval_s` or `maximum_time_step_s`. |
| `reaction derivative step underflow` | `src/kinetics/reactiontrace.cpp`, `integrateLocal()` | The replayed integration shrank its step below the resolution of the time variable. As above. |
| `reaction derivative invalid step length` | `src/kinetics/reactiontrace.cpp`, `integrateLocal()` | The replayed step length became zero, negative or NaN. As above. |
| `reaction derivative integration limit` | `src/kinetics/reactiontrace.cpp`, `integrateLocal()` | The replayed integration took 10,000 steps without reaching the end of the interval. As above. |
| `reaction derivative dimensions differ or values are nonfinite` | `src/kinetics/reactiontrace.cpp`, `finite()` | A seed, constant vector or field passed to the derivative has the wrong length or holds a non-finite value. Pass finite values sized to the recorded species and constants. |
| `reaction trace requires compiled laws and a finite positive interval` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | Internal: thrown inside a step while recording; the solver always compiles first and steps forward. |
| `reaction trace missing a required derived field` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | Internal: a law uses a derived field the step did not supply. |
| `reaction area/volume factors must be nonnegative` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | Internal: a negative surface or bed area-per-volume factor. |
| `reaction trace position size mismatch` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | Internal: the cell-position flags do not match the cell count. |
| `reaction trace missing position flags` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | Internal: scoped laws without cell-position flags. |
| `scoped reaction trace requires positive thickness` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::capture` | A `SURFACE` or `BED` law is recorded while some layer has zero thickness. Raised inside the step, which then fails with `recording the reactive trace: scoped reaction trace requires positive thickness`. Keep every column wet with layers of positive thickness, or record without scoped laws. |
| `empty reaction trace` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::before`, `ReactionStep::constants` | Internal: a step record holds no data. |
| `native reaction replay failed: <message>` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::evaluate` | Re-running the recorded reaction step failed; `<message>` is the integration's own message (above). Shorten the step as for the step limits above. |
| `reaction derivative operator differs from native solve` | `src/kinetics/reactiontrace.cpp`, `ReactionStep::jvp`, `ReactionStep::vjp` | The differentiated replay differs from the native result by more than 2e-11 relative, so the derivative would not describe the step the model took. Report it with the deck and case. |

## A.7 Species, Transport and Settling {#fvq_engine_msg_transport}

Species registration runs while the component initializes, after the reaction deck is parsed, in
the order temperature, deck species, recorded-inflow species, `conservative_species`; its messages
appear unprefixed after `Argument initialization failed: `. Through the C ABI,
`fvq_sim_add_species` returns `FVQ_ERR_SPECIES`. Settling checks run during reaction configuration
(`configuring kinetics: `, A.6). The trace messages of A.7.3 come from the scalar and reactive
derivative records (component `jvp()`/`vjp()`, C ABI trace functions with `FVQ_ERR_INVALID_ARGUMENT`).

### A.7.1 Species registry

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `species id must not be empty` | `src/state/speciesregistry.cpp`, `SpeciesRegistry::add` | A species id is the empty string (for example `""` as a key of `conservative_species`, or `fvq_sim_add_species` with `""`). |
| `species '<id>' is already registered` | `src/state/speciesregistry.cpp`, `SpeciesRegistry::add` | Two inputs register the same id: a deck species also listed in `conservative_species` or declared by the recorded-inflow file, a deck species named `__TEMPERATURE__` (the internal name of temperature), or the same id added twice through the C ABI. Register each species in one place. |
| `temperature is already registered` | `src/state/speciesregistry.cpp`, `SpeciesRegistry::add` | `fvq_sim_add_temperature` (or the C++ equivalent) was called twice. The component registers temperature once. |
| `water age is already registered` | `src/state/speciesregistry.cpp`, `SpeciesRegistry::add` | Water age was added twice (`fvq_sim_add_age`, or a second `WaterAgeTemplate`). |

### A.7.2 Settling

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `settling velocity must be non-negative; buoyant rise is not modeled here` | `src/transport/settling.cpp`, `SettlingSet::setVelocity` | A `[SETTLING]` velocity (m/s) is negative. Only downward settling is modeled. |
| `species '<id>' is a property of the water (temperature or age); it cannot settle` | `src/transport/settling.cpp`, `SettlingSet::setVelocity` | A settling velocity was given for the temperature or water-age species. Only particulate species settle. |
| `species '<id>' is benthic and already on the bed; it cannot settle` | `src/transport/settling.cpp`, `SettlingSet::setVelocity` | A `[SETTLING]` line names a `BENTHIC` species as the settling species. Name the water-column species, and the benthic one as the receiver. |
| `'<id>' is transported, so material settled into it would be advected away again; a benthic receiver must be a bed species (BENTHIC in a deck)` | `src/transport/settling.cpp`, `SettlingSet::setBenthicReceiver` | The receiver of a `[SETTLING]` line is a water-column species. Declare the receiver with `BENTHIC` in `[SPECIES]` (`SpeciesKind::MsxBenthic` is the C++ name of that kind). |
| `species index <index> is out of range for the settling set` | `src/transport/settling.cpp`, `SettlingSet::setVelocity`, `SettlingSet::setBenthicReceiver` | Internal: the deck configuration resolves species first. |
| `benthic species index <index> is out of range` | `src/transport/settling.cpp`, `SettlingSet::setBenthicReceiver` | Internal, as above. |

### A.7.3 Scalar and reactive traces

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `scalar trace dimension mismatch or nonfinite value` | `src/transport/scalartrace.cpp`, `finite()` | An array passed to a scalar trace (`fvq_scalar_trace_evaluate`, `_jvp`, `_vjp`) has the wrong length or holds a non-finite value. |
| `scalar differentiation requires positive finite cell volumes` | `src/transport/scalartrace.cpp`, `ScalarStep::capture` | A recorded step has a cell with zero, negative or non-finite volume. Thrown inside the step (C ABI: `FVQ_ERR_INTERNAL`); it indicates a dry or collapsed cell. |
| `inconsistent scalar history` | `src/transport/scalartrace.cpp`, `ScalarTrajectory::steps` | Internal: the recorded step list does not match its count. |
| `diffusion multiplier must be positive and finite` | `src/transport/scalartrace.cpp`, `ScalarTrajectory::evaluate` | The diffusion multiplier passed to `fvq_scalar_trace_evaluate` is zero, negative or not finite. Pass 1 to replay the recorded diffusion. |
| `nonfinite diffusion direction` | `src/transport/scalartrace.cpp`, `ScalarTrajectory::jvp` | The diffusion tangent passed to `fvq_scalar_trace_jvp` is not finite. |
| `scalar pullback overflow` | `src/transport/scalartrace.cpp`, `ScalarTrajectory::vjp` | The diffusion-multiplier adjoint overflowed. Scale the cotangents down. |
| `reactive trace dimensions differ or values are nonfinite` | `src/transport/reactivetrace.cpp`, `finite()` | A state or parameter array passed to a reactive trace has the wrong length or holds a non-finite value. |
| `inconsistent reactive history` | `src/transport/reactivetrace.cpp`, `ReactiveTrajectory::steps` | Internal: the recorded step list does not match its count. |

## A.8 Meshes and Sigma Layers {#fvq_engine_msg_mesh}

These messages come from building the horizontal mesh, extruding it into sigma layers, and attaching storage curves. The same checks run in four places, and each adds its own prefix. `fvqual mesh`, `fvqual import-mesh` and `fvqual inspect-mesh` print `error: <message>` and exit 1. In `fvqual run` the mesh is built in `prepare()`, which the validation probe also runs inside `initialize()`, so a bad mesh stops the composition while it loads: `composition failed: Component "<id>" failed to reach Initialized after initialize()`, then a line `  - Argument initialization failed: building the horizontal mesh: <message>` (or `building the layered mesh: <message>`). Sigma errors from `sigma_interfaces` appear on that line without a stage prefix, because the component resolves the interfaces while it reads its arguments. The C ABI returns `FVQ_ERR_MESH` (horizontal and layered mesh), `FVQ_ERR_SIGMA` (sigma specification) or `FVQ_ERR_DRY_COLUMN` (a layered-mesh message that contains "bed"), with the text in `fvq_last_error()`. During a run the layered mesh is rebuilt after every internal step, so the surface check in A.8.2 can also fail at update time (see A.9). @ref fvq_engine_ch2_meshes "Section 2.3" describes the mesh inputs.

Some messages that reach the same lines come from the HydroCouple SDK, not from FVQual: mesh-file and package readers, the `MeshDefinition` consistency check (texts that start `MeshDefinition: `), the surface-mesh importer (for example `surface mesh line <n>: cell needs vertex IDs and SWMM roughness`), and the sigma checks listed in A.8.4.

### A.8.1 Horizontal mesh

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `horizontal mesh has no faces` | `src/mesh/horizontalmesh.cpp`, `HorizontalMesh::build`; `src/mesh/layeredmesh.cpp`, `LayeredMesh::build` | The mesh definition has zero faces, or the layered mesh was built on an empty horizontal mesh. Supply a mesh with at least one face. |
| `horizontal mesh has non-finite coordinates or elevations` | `HorizontalMesh::build` | A node x, y or z is NaN or infinite. Correct the node coordinates and bed elevations in the source mesh. |
| `face <f> has fewer than 3 nodes` | `HorizontalMesh::build` | Face `<f>` (zero-based, in the mesh's face order) lists one or two nodes. Give every face at least three nodes. |
| `face <f> repeats a node` | `HorizontalMesh::build` | A node index appears twice in face `<f>`. Remove the duplicate from the face's node list. The SDK importer refuses the same mistake in a 2DM or SWMM-2D file first, with `mesh face repeats a node`. |
| `face <f> has a zero-length edge` | `HorizontalMesh::build` | Two consecutive nodes of face `<f>` have identical x and y. Merge the coincident nodes or drop one from the face. |
| `face <f> is not a simple polygon` | `HorizontalMesh::build` | Two non-adjacent edges of face `<f>` cross or touch (a bow-tie face, or a node lying on another edge of the same face). List the face's nodes in order around its outline. |
| `face <f> is not a strictly convex quadrilateral` | `HorizontalMesh::build` | Face `<f>` has four nodes and one corner turns the other way or is straight (three collinear nodes). Split the quadrilateral into two triangles, or move the node that makes it concave. |
| `face <f> is degenerate (zero or ill-defined area)` | `HorizontalMesh::build` | The plan area of face `<f>` is zero or not a number. Move the face's nodes apart. |
| `edge (<a>, <b>) is shared by more than two faces (non-manifold mesh)` | `HorizontalMesh::build` | A third face uses the edge between nodes `<a>` and `<b>`. Remove the duplicated or overlapping face. |
| `adjacent faces overlap or traverse a shared edge in the same direction` | `HorizontalMesh::build` | After FVQual turns every face counter-clockwise, two faces that share an edge run along it in the same direction, so one lies on top of the other. Remove the overlapping face or correct its nodes. |
| `edge <e> has zero length` | `HorizontalMesh::build` | Edge `<e>` joins two nodes with identical x and y. Not reachable after the zero-length-edge check above; it guards the edge geometry. |
| `edge <e> has a nonpositive centroid-to-face normal distance` | `HorizontalMesh::build` | A face centroid lies on or beyond edge `<e>` along the edge normal (a badly shaped sliver face, or a face whose centroid falls outside it). Reshape the faces next to edge `<e>`; `fvqual inspect-mesh` reports the minimum normal distance. |
| `distinct used nodes <a> and <b> have duplicate coordinates; merge and remap explicitly` | `src/mesh/horizontalmesh.cpp`, `validateGlobalGeometry` | Two different nodes that faces use sit at the same x and y. Nodes no face uses are not checked. Merge the two nodes in the source mesh and renumber the faces that use them. |
| `faces <f> and <g> overlap (crossing edges)` | `validateGlobalGeometry` | An edge of face `<f>` crosses an edge of face `<g>`. Remove the overlap in the mesh generator. |
| `faces <f> and <g> have a T-junction or partially overlapping edges` | `validateGlobalGeometry` | A node of one face lies on an edge of the other without being one of that edge's end nodes, or two edges overlap along part of their length. Split the long edge at the node so both faces share the same edge. |
| `faces <f> and <g> overlap (contained vertex)` | `validateGlobalGeometry` | A node of one face lies strictly inside the other face. Remove the overlap. |
| `boundary branches at node <n> (non-manifold vertex)` | `validateGlobalGeometry` | Node `<n>` touches a number of boundary edges other than 0 or 2, for example two domains that meet at a single corner. Separate the domains or join them along a shared edge. |

### A.8.2 Layered mesh and storage curves

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `layered mesh has not been built` | `src/mesh/layeredmesh.cpp`, `LayeredMesh::updateSurface` | A C++ caller updated the free surface before `LayeredMesh::build`. No input causes it. |
| `surface elevation array has <n> entries; expected <m>` | `LayeredMesh::regenerate`; `src/hydro/barotropicsolver.cpp`, `BarotropicSolver::setSurface` | The free-surface array does not have one value per face. The component and the C ABI size it from the mesh, so it is reachable only from C++ code that calls these functions directly. |
| `column <c> has a free surface at or below its bed (<surface> <= <bed>); every column must be wet (three-dimensional wetting and drying is not implemented)` | `LayeredMesh::regenerate` | The water surface of column `<c>` is not above its bed. At start-up: from `fvqual mesh --surface <z>` with `<z>` at or below the bed, or from the C ABI's initial surface (`FVQ_ERR_DRY_COLUMN`); a composition is stopped earlier by `initial water surface must lie above bed in every face`. During a run: the column drained dry in the last internal step, because the layered solver has no wetting and drying. Raise the surface, deepen the bed, or reduce the withdrawals that empty the column. |
| `attach the horizontal mesh with build() before setting hypsography` | `LayeredMesh::setHypsography` | A C++ caller attached a storage curve before `LayeredMesh::build`. No input causes it. |
| `column <c> is out of range` | `LayeredMesh::setHypsography`; `BarotropicSolver::setHypsography` | A storage curve names a column index outside the mesh. Reachable only from C++ code; the W2 importer and the solver pass valid indices. |
| `hypsography needs one area per elevation; got <n> and <m>` | `LayeredMesh::setHypsography` | The elevation and area arrays of a storage curve differ in length. Give one plan area per elevation. |
| `hypsography needs at least two samples to interpolate between` | `LayeredMesh::setHypsography` | A storage curve has fewer than two samples. Give at least two elevations. |
| `hypsographic area must be non-negative` | `LayeredMesh::setHypsography` | A plan area is negative or not a number. Correct the area. |
| `hypsographic elevations must increase strictly` | `LayeredMesh::setHypsography` | Elevations repeat or decrease. List them from the lowest to the highest, each higher than the last. |
| `hypsographic area must not decrease with elevation` | `LayeredMesh::setHypsography` | A plan area is smaller than the one below it (the basin narrows upward). A storage curve must widen upward or stay constant; hold the wider value above the narrowing. |

### A.8.3 Sigma specification and UGRID input

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `minLayerThickness must be non-negative` | `src/mesh/sigmaspec.cpp`, `SigmaSpec::resolve` | `fvqual mesh --min-thickness` or the C ABI sigma specification has a negative minimum layer thickness. Use 0 or a positive thickness in m. |
| `layerCount must be at least 1` | `SigmaSpec::resolve` | `fvqual mesh --layers` is 0 or negative, or a C ABI uniform or stretched specification has no layers. Give at least one layer. A composition reports a zero `layer_count` as `layer count must be at least 1` before this check runs. |
| `stretched layering requires theta > 0` | `SigmaSpec::resolve` | A C ABI stretched specification has a stretching intensity of 0 or less. `fvqual mesh --theta` switches to uniform layering for a theta of 0 or less, so the CLI cannot raise it. Give a positive theta or request uniform layering. |
| `stretching blend b must lie in [0, 1]` | `SigmaSpec::resolve` | A C ABI stretched specification has a surface/bed blend below 0 or above 1. The CLI does not set it. Use a value from 0 to 1. |
| `explicit layering needs at least 2 interfaces` | `SigmaSpec::resolve` | `sigma_interfaces` (or a C ABI explicit specification) has fewer than two values. List every interface, both 0 and 1 included: n layers need n + 1 values. |
| `cannot read '<path>': this FVQual build has NetCDF support disabled (configure with -DFVQual_USE_NETCDF=ON)` | `src/io/ugridreader.cpp`, `UgridReader::read` | The build has no NetCDF. `fvqual mesh` and the C ABI test for NetCDF support before they call the reader and print their own message, so only C++ callers see this one. Rebuild FVQual with `-DFVQual_USE_NETCDF=ON`. |
| `Haney steepness max r = <r> (limit <limit>) — <n> interior edge(s) exceed the limit, worst at edge <edge>; consider bathymetry smoothing or a hybrid z-sigma coordinate` | `src/mesh/layeredmesh.cpp`, `HaneyReport::summary` | Printed by `fvqual mesh` as its last line; `fvqual mesh` then exits 1. The steepness ratio of the sigma layers across `<n>` interior edges exceeds the `--haney-limit` (default 0.2), so sigma pressure-gradient errors are likely there. Smooth the bathymetry around `<edge>`, refine the mesh across the slope, or raise the limit deliberately. When no edge exceeds it the line ends `— pass` and the command exits 0. |

### A.8.4 SDK sigma messages passed through

The component, `fvqual mesh` and the C ABI pass these HydroCouple SDK messages through unchanged. They are listed here because `sigma_interfaces` is where they usually arise.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `sigma distribution must span [0, 1] exactly` | SDK, `SigmaLayering::validate` | The first interface is not exactly 0 or the last is not exactly 1. Start `sigma_interfaces` at 0 (surface) and end it at 1 (bed). |
| `sigma distribution must be strictly increasing (violated at interface <k>)` | SDK, `SigmaLayering::validate` | Interface `<k>` (zero-based) is not greater than the one before it. Order the interfaces from surface to bed without repeats. |
| `column <c> has non-positive depth (surface <surface>, bed <bed>)` | SDK, `SigmaGridGenerator::build` | Reached only when the depth check in A.8.2 has been bypassed; FVQual tests the surface first. |

## A.9 Hydrodynamic and Thermal Solvers {#fvq_engine_msg_hydro}

These messages come from the internal (three-dimensional) and external (barotropic) modes of `src/hydro`, their checkpoints, the derivative traces, and the qualified thermal column. In `fvqual run`, solver set-up errors appear while the composition loads, because the validation probe runs `prepare()` inside `initialize()`: `composition failed: Component "<id>" failed to reach Initialized after initialize()`, then `  - Argument initialization failed: <stage>: <message>`, where `<stage>` is `initialising the solver` (`InternalModeSolver::initialize`), `configuring reservoir operations` (open boundaries and schedules), `applying mesh roughness`, `compiling kinetics` or `configuring derivatives` (the reactive trace that `conditional_species_derivatives` 1 starts). Errors during a coupling interval are wrapped `advancing the solver: <message>` (a recorded-inflow interval adds `; interval rolled back`), and `fvqual run` prints the full text as `error [<id>]: advancing the solver: <message>` after `workflow error: component '<id>' failed during update`; embedding hosts and HydroCouple Composer read it from the component's `errors()`. The C ABI returns the text in `fvq_last_error()`, mostly with `FVQ_ERR_INVALID_ARGUMENT` (`FVQ_ERR_DRY_COLUMN` when an initialization message contains "dry"). Many rows below are guards on the C++ API that no composition or C ABI call can reach; the table says so.

### A.9.1 Internal mode (src/hydro/internalmode.cpp)

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `internal mode needs a layered mesh with at least one layer` | `InternalModeSolver::initialize` | The layered mesh has no columns or no layers. The component and the C ABI build the mesh first, so only C++ callers reach it. |
| `state store was allocated for a different mesh` | `InternalModeSolver::initialize` | The state store's cell count differs from the mesh's. A C++ caller allocated the state for another mesh; allocate it after building the layered mesh. |
| `gravity and reference density must be positive` | `InternalModeSolver::initialize` | The C ABI options (`gravity`, `referenceDensity` in `FVQ_Options`) hold zero or a negative value. Use positive values (9.81 m/s² and 1000 kg/m³ are the defaults). |
| `stable mixing scales must be finite and nonnegative, and require Richardson mixing` | `InternalModeSolver::initialize` | A C++ caller set a stable viscosity or diffusivity scale that is negative or not finite, or set one other than 1 together with the k-epsilon closure. Not exposed in compositions or the C ABI. |
| `the Courant number must lie in (0, 1]` | `InternalModeSolver::initialize`; `BarotropicSolver::initialize` | The C ABI option `cflNumber` is 0, negative or above 1. Use a value in (0, 1]. The external mode always receives its own default Courant number from the internal mode, so its copy of the check is reachable only from C++ callers. |
| `salinity species '<id>' is not registered` | `InternalModeSolver::initialize` | A C++ caller named a salinity species the registry does not hold. Not exposed in compositions or the C ABI. |
| `column <c> is dry; the internal mode requires every column to be wet (three-dimensional wetting and drying is deferred to F3.4)` | `InternalModeSolver::initialize` | Column `<c>` has zero depth. The layered mesh refuses a dry column before the solver sees it, so this is a second guard. |
| `roughness requires one value per initialized column` | `InternalModeSolver::setManning` | Roughness was applied before the solver was initialized, or with a count other than one value per face. The component and the C ABI pass the mesh package's roughness after initialization, and the SDK checks its length, so only C++ callers reach it. |
| `roughness must be finite and nonnegative` | `InternalModeSolver::setManning` | A per-face Manning roughness is negative or not finite. The SDK refuses such a mesh package when it reads it, so in practice only C++ callers reach it. Correct the roughness in the mesh source. |
| `internal mode has not been initialized` | `InternalModeSolver::bindOpenBoundaries`, `InternalModeSolver::compileReactions`, `InternalModeSolver::step`, `InternalModeSolver::advance` | A C++ caller used the solver before `initialize`. The C ABI refuses the call earlier with its own lifecycle message. |
| `internal time step must be positive` | `InternalModeSolver::step` | `fvq_sim_step` was called with a step of 0, a negative step or a non-finite one. Pass a positive step in seconds. |
| `advance duration must be non-negative` | `InternalModeSolver::advance`; `BarotropicSolver::advance` | `fvq_sim_advance` was called with a negative or non-finite duration. Pass a duration of 0 or more seconds. |
| `reaction network has rate laws but has not been compiled; call compileReactions()` | `InternalModeSolver::step` | A C++ caller configured rate laws and stepped without compiling them. The component and the C ABI compile the network during set-up. |
| `open boundaries are already bound` | `InternalModeSolver::bindOpenBoundaries` | Open boundaries were bound twice. The operations configuration binds them once; only C++ callers reach it. |
| `no open boundaries have been added to the external mode` | `InternalModeSolver::bindOpenBoundaries` | Binding was requested with no open boundary defined. The operations configuration binds only when `open_boundaries` has rows. |
| `the external mode reports open boundaries but no edge carries one` | `InternalModeSolver::bindOpenBoundaries` | Internal consistency check between the two modes. No input causes it; report it with the case. |
| `open boundaries have not been bound; call bindOpenBoundaries()` | `InternalModeSolver::setBoundaryValue` | A boundary value was set before the boundaries were bound. Only C++ callers reach it. |
| `boundary index <i> is out of range` | `InternalModeSolver::setBoundaryValue` | The boundary index does not name a defined boundary. Only C++ callers reach it; the operations configuration passes its own indices. |
| `species '<id>' is not registered` | `InternalModeSolver::setBoundaryValue` | A boundary value names a species the registry lacks. The operations configuration refuses an unknown species in `open_boundaries` concentrations first, with its own message. |

### A.9.2 Derivative traces

The scalar trace is started only through the C ABI. The reactive trace is started by the component when `conditional_species_derivatives` is 1 (at `prepare()`, then at the start of every coupling interval) and by the C ABI.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `scalar trace requires an initialized solver and valid species` | `InternalModeSolver::scalarTraceSupported` | The C ABI requested a trace before initialization or for a species index outside the registry. Initialize first and pass a registered species. |
| `scalar trace supports passive pollutants only; temperature, salinity and age derivatives are not qualified` | `InternalModeSolver::scalarTraceSupported` | The traced species is temperature, salinity, a water-age tracer or another non-pollutant kind. Trace a passive pollutant. |
| `scalar trace requires upwind, zero horizontal diffusion, no reactions, settling, internal transfers or open boundaries` | `InternalModeSolver::scalarTraceSupported` | The simulation uses MUSCL-FCT advection, a nonzero horizontal diffusivity, a reaction network, settling, internal transfers or open boundaries. The derivative is qualified only without them; remove them from the configuration for a derivative run. |
| `end the reactive trace before starting a scalar trace` | `InternalModeSolver::beginScalarTrace` | A reactive trace is recording. End it first. |
| `scalar trace step limit must lie in [1,10000]` | `InternalModeSolver::beginScalarTrace` | The requested step limit is 0 or above 10000. Pass a limit in that range. |
| `scalar trace requires finite state and positive cell volumes` | `InternalModeSolver::beginScalarTrace` | The traced concentrations contain NaN or infinity, or a cell has no volume. Correct the initial state. |
| `scalar trace step limit reached; end recording or start a new trace` | `InternalModeSolver::scalarTraceReady` | The trace already holds as many steps as its limit allows. End the trace, or start a new one with a larger limit or over a shorter interval. |
| `recorded scalar state or clock was changed outside the solver; start a new trace` | `InternalModeSolver::scalarTraceReady` | The caller changed the traced concentrations or the clock (for example by restoring a checkpoint) between recorded steps. Start a new trace after the change. |
| `scalar trace requires positive finite cell volumes` | `InternalModeSolver::scalarTraceReady` | A cell volume became zero or not finite during the trace. The trace cannot continue; start a new one from a valid state. |
| `reactive trace needs an initialized solver and compiled reactions` | `InternalModeSolver::reactiveTraceSupported` | The trace was requested before initialization or before the reaction network was compiled. Only C ABI and C++ callers reach it. |
| `reactive trace requires upwind, zero horizontal diffusion, no settling, transfers, open boundaries or self-shading` | `InternalModeSolver::reactiveTraceSupported` | The configuration uses MUSCL-FCT advection, `horizontal_diffusivity_m2_s` above 0, a settling velocity, `internal_transfers`, `open_boundaries`, or a light field that depends on the reacting species (self-shading). With `conditional_species_derivatives` 1 the component selects upwind advection itself, so the cause is one of the others. Remove it, or set `conditional_species_derivatives` to 0. |
| `reactive trace refuses temperature, salinity or age rate laws` | `InternalModeSolver::reactiveTraceSupported` | The reaction deck has a rate law for temperature, salinity or a water-age species. Remove that rate law, or set `conditional_species_derivatives` to 0. |
| `reactive trace needs 1..10000 steps and no active scalar trace` | `InternalModeSolver::beginReactiveTrace` | The C ABI asked for 0 or more than 10000 steps, or a scalar trace is recording. The component always asks for 10000. |
| `reactive trace needs at least one pollutant or MSX species` | `InternalModeSolver::beginReactiveTrace` | `conditional_species_derivatives` is 1 but the model holds only temperature (and salinity or age tracers). Declare a pollutant in `conservative_species` or the reaction deck, or set the flag to 0. |
| `reactive trace requires finite concentrations` | `InternalModeSolver::beginReactiveTrace` | A traced concentration is NaN or infinite at the start of the interval. Correct the initial concentrations or the input that made them non-finite. |
| `reactive trace requires wet positive-volume cells` | `InternalModeSolver::beginReactiveTrace` | A cell has zero or non-finite volume. Check the initial surface and bed. |
| `reactive trace step limit reached` | `InternalModeSolver::reactiveTraceReady` | The coupling interval needed more than 10000 internal steps (the component's limit). Shorten `coupling_interval_s`, or raise `maximum_time_step_s` if the stability limit allows a longer step. |
| `reactive state changed outside the solver; start a new trace` | `InternalModeSolver::reactiveTraceReady` | The traced concentrations changed between recorded steps outside the solver (a C ABI caller wrote the state). Start a new trace after the change. |
| `reaction constants changed during a trace` | `InternalModeSolver::reactiveTraceReady` | A kinetic constant changed after the trace started. The component applies `reaction_constants` before it starts each interval's trace, so only C ABI callers reach it; change constants between traces. |
| `reactive trace requires positive finite volumes` | `InternalModeSolver::reactiveTraceReady` | A cell volume became zero or not finite during the trace. Start a new trace from a valid state. |

### A.9.3 External mode (src/hydro/barotropicsolver.cpp)

The internal mode drives the external mode with arrays it sizes itself, and the operations configuration checks boundary edges before it adds them, so most of these are reachable only from C++ code that uses `BarotropicSolver` directly. The rows say where an input can reach them.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `barotropic solver needs a mesh with at least one face` | `BarotropicSolver::initialize` | The horizontal mesh is empty. Only C++ callers reach it. |
| `gravity and water density must be positive` | `BarotropicSolver::initialize` | A C++ caller set gravity or water density to 0 or less. The internal mode passes its own, already checked, values. |
| `dryDepth must be non-negative` | `BarotropicSolver::initialize` | A C++ caller set a negative dry-depth threshold. |
| `time-step bounds must satisfy 0 < minTimeStep <= maxTimeStep` | `BarotropicSolver::initialize` | A C++ caller set a minimum step of 0 or less, or a maximum below the minimum. The internal mode passes the external mode its default bounds, so `maximum_time_step_s` does not reach this check. |
| `velocity arrays must have one entry per column` | `BarotropicSolver::setVelocity` | Array length differs from the face count. Only C++ callers reach it. |
| `manning array must have one entry per column` | `BarotropicSolver::setManning` | Array length differs from the face count. The internal mode checks the length first. |
| `manning roughness must be non-negative` | `BarotropicSolver::setManning` | A roughness is negative. The internal mode checks first. |
| `body acceleration arrays must have one entry per column` | `BarotropicSolver::setBodyAcceleration` | Array length differs from the face count. Only C++ callers reach it. |
| `wind stress arrays must have one entry per column` | `BarotropicSolver::setWindStress` | Array length differs from the face count. Only C++ callers reach it. |
| `column source array must have one entry per column` | `BarotropicSolver::setColumnSource` | Array length differs from the face count. Only C++ callers reach it. |
| `barotropic solver has not been initialized` | `BarotropicSolver::addBoundary`, `BarotropicSolver::step`, `BarotropicSolver::advance` | A C++ caller used the solver before `initialize`. |
| `boundary '<id>' has no edges` | `BarotropicSolver::addBoundary` | A boundary lists no edges. `open_boundaries` refuses an empty `node_pairs` first. |
| `an inflow's specific discharge is positive into the domain; use a Stage or Transmissive boundary to let water leave` | `BarotropicSolver::addBoundary` | An `open_boundaries` row of `type` `inflow` has a negative `specific_discharge_m2_s` (the first schedule record sets the value as well). Inflow discharge is positive into the domain in m²/s; to let water leave, use a `stage` or `transmissive` boundary. Reported as `configuring reservoir operations: <message>`. |
| `boundary '<id>' references edge <e>, which this mesh does not have` | `BarotropicSolver::addBoundary` | The edge index is outside the mesh. `open_boundaries` maps node pairs to edges and refuses unknown pairs first. |
| `boundary '<id>' references edge <e>, which is interior; only unpaired edges lie on the boundary` | `BarotropicSolver::addBoundary` | The edge has a face on both sides. `open_boundaries` refuses interior pairs first, with `boundary pair is not an exterior reservoir edge`. |
| `edge <e> already carries a boundary condition` | `BarotropicSolver::addBoundary` | Two boundaries claim the same edge. `open_boundaries` refuses a repeated edge first, with `boundary edge assigned more than once`. |
| `boundary index is out of range` | `BarotropicSolver::setBoundaryDischarge`, `BarotropicSolver::setBoundaryStage` | The boundary index names no boundary. Only C++ callers reach it. |
| `an inflow's specific discharge is positive into the domain` | `src/forcing/operationsconfiguration.cpp`, `schedule()`; `BarotropicSolver::setBoundaryDischarge` | A `schedule` record of an `open_boundaries` row sets `specific_discharge_m2_s` below 0. Scheduled values are checked when the run is configured (`configuring reservoir operations: <message>`), the same as the static value; the solver repeats the check when a C++ caller sets the discharge during a run. Inflow discharge is positive into the domain in m²/s. |
| `initialize the solver before setting a storage curve` | `BarotropicSolver::setHypsography` | A C++ caller attached a storage curve before `initialize`. |
| `a storage curve needs at least two matching elevation/area samples` | `BarotropicSolver::setHypsography` | Arrays differ in length or hold fewer than two samples. The layered mesh checks the same curve first. |
| `storage-curve elevations must increase strictly` | `BarotropicSolver::setHypsography` | Elevations repeat or decrease. The layered mesh checks first. |
| `storage area must not decrease with elevation` | `BarotropicSolver::setHypsography` | An area is smaller than the one below it. The layered mesh checks first. |
| `storage area must be positive at every sampled elevation` | `LayeredMesh::setHypsography`, `BarotropicSolver::setHypsography` | The lowest sample of a storage curve has zero area. The external mode divides by the area at the surface, so the curve is refused when it is set. The W2 importer and the thermal column always give a positive bottom area; a C++ caller must too. |
| `time step must be positive` | `BarotropicSolver::step` | A C++ caller stepped the external mode with a step of 0 or less. |

### A.9.4 Checkpoints (src/hydro/internalcheckpoint.cpp)

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `checkpoint requires an initialized solver` | `InternalModeSolver::checkpoint` | A checkpoint was taken before `initialize` finished. The component and the C ABI check their own lifecycle first. |
| `pressure closure does not support checkpoint replay` | `InternalModeSolver::InternalModeSolver` (checkpoint copy) | A C++ caller installed a custom pressure closure that does not implement `clone()`. The solver copies itself for every checkpoint, including the rollback it takes inside a step when structures or open boundaries are present, so those runs fail. Implement `clone()` in the closure. |
| `checkpoint belongs to another solver configuration` | `InternalModeSolver::restoreCheckpoint` | The checkpoint came from another solver, or from this one before it was initialized again. Take a new checkpoint after re-initializing. |
| `checkpoint state dimensions changed` | `InternalModeSolver::restoreCheckpoint` | The state arrays changed size since the checkpoint was taken. Internal consistency check; configuration dimensions are fixed at initialization. |

### A.9.5 Local differentiation tape (src/hydro/differential.hpp)

The local tape evaluates derivatives when the component's `jvp`/`vjp`, the C ABI's derivative calls, or the thermal column ask for them, so these texts appear as the derivative call's failure message.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `mixed local differentiation tapes` | `Tape::op` | Internal consistency check: two values from different tapes met in one operation. Report it with the case. |
| `nonfinite local derivative` | `Tape::op` | A value or partial derivative on the tape is NaN or infinite, for example a rate law that divides by a zero concentration or takes the logarithm of zero. Change the rate law or the state so it is differentiable at that point. |
| `local tangent dimensions differ` | `Tape::jvp` | Internal consistency check on the seed length. Report it with the case. |
| `local cotangent dimensions differ` | `Tape::vjp` | Internal consistency check on the cotangent length. Report it with the case. |
| `variable exponent requires a positive base for differentiation` | `pow` (traced base and exponent) | A rate law raises a base of zero or less to an exponent that depends on traced values. Keep the base positive, or make the exponent a constant. |

### A.9.6 Qualified thermal column (src/hydro/thermalcolumn.cpp)

The thermal column is built and differentiated through the C ABI (`fvq_column_create`, `fvq_column_evaluate`, `fvq_column_jvp`, `fvq_column_vjp`); each failure returns `FVQ_ERR_INVALID_ARGUMENT` with the text below.

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `thermal column requires a finite closed fixed-step column, upwind, Richardson mixing, zero bed friction/Coriolis/horizontal mixing` | `ThermalColumnTrace::ThermalColumnTrace` | The configuration is outside the qualified column: `layers` outside 1 to 64, a step `dt_s` or `duration_s` of 0 or less, more than 10000 steps, `depth_m` or `surface_area_m2` of 0 or less, `bed_area_fraction` outside (0, 1], a negative `checkpoint_stride`, or options that enable bed friction, Coriolis, the k-epsilon closure, horizontal viscosity or diffusivity, or MUSCL-FCT advection. Bring the configuration back inside these limits. |
| `native thermal-column forward qualification failed` | `ThermalColumnTrace::ThermalColumnTrace` | The column's replay of the native solver differs from the native run by more than 2e-10 at some step, so its derivatives would not describe the native model. Report it with the configuration. |
| `thermal column dimensions differ or values are nonfinite` | `src/hydro/thermalcolumn.cpp`, `finite` | An initial state, parameter vector, seed or cotangent has the wrong length or holds NaN or infinity. The state has 3 × `layers` values (temperature, then the two shear components); the parameter vector has one value per name in the column metadata. |
| `thermal column coefficients must be nonnegative` | `validateParameters` | One of wind speed, shortwave, neutral viscosity, background viscosity or diffusivity, the stable viscosity or diffusivity scale, attenuation, the evaporation coefficients or the drag coefficient is negative. Use 0 or more. |
| `thermal column parameter outside its supported physical range` | `validateParameters` | The depth scale, area scale or heat capacity is 0 or less, cloud cover is outside [0, 1], or air or dew-point temperature is outside (-100, 100) °C. Correct the parameter. |
| `thermal column replay does not match its native baseline` | `ThermalColumnTrace::validateReplay` | During `jvp` or `vjp` a recomputed state differs from the recorded run beyond 2e-9 relative. Internal consistency check; report it with the configuration. |
| `thermal derivative refused near a density/mixing/clamp branch; use full-run ensembles` | `ThermalColumnTrace::jvp`, `ThermalColumnTrace::vjp` | The baseline run passed close to a switch in the density, mixing or clamping logic, where the local derivative does not describe the response. Estimate the sensitivity from an ensemble of full runs instead, or move the configuration away from the switch. `fvq_column_size` reports whether derivatives are supported before you ask. |

## A.10 Layered UGRID Results Writer {#fvq_engine_msg_writer}

`LayeredUgridWriter` writes layered fields to a CF-1.11/UGRID-1.0 NetCDF-4 file. No shipped application calls it: `fvqual run` accepts only `csv` writers, and the C ABI does not expose it. `tests/test_ugrid_roundtrip.cpp` exercises it, and C++ embedders construct it directly. `initialize()`, `write()` and `finalize()` return a NetCDF status code (`NC_EINVAL` or `NC_EBADID` for FVQual's own checks, -1 when NetCDF is disabled), and `errorMessage()` returns the text below. NetCDF failures read `<context>: <NetCDF error text>`, where the NetCDF error text comes from `nc_strerror`.

### A.10.1 Set-up and snapshot checks

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `layered writer needs at least two sigma interfaces` | `src/io/layeredugridwriter.cpp`, `LayeredUgridWriter::initialize` | The vertical metadata lists fewer than two sigma interfaces (no layer). Pass the layer interfaces, 0 to 1. |
| `bed elevation array has <n> entries; expected one per face (<faces>)` | `LayeredUgridWriter::initialize` | The bed elevation array does not have one value per face. Pass one bed elevation per face, in m, positive up. |
| `the CF sigma formula needs a free-surface column field named '<id>'; register it with addColumnField() or call setSurfaceFieldId()` | `LayeredUgridWriter::initialize` | No column field carries the surface id (default `eta`) that the CF `formula_terms` attribute names. Register the free-surface field as a column field, or name the field that holds it with `setSurfaceFieldId()`. |
| `writer was not initialized` | `LayeredUgridWriter::write` | `write()` was called before a successful `initialize()`. |
| `snapshot is missing registered field '<id>'` | `LayeredUgridWriter::write` | A snapshot lacks a field registered with `addLayeredField()` or `addColumnField()`. Capture every registered field in every snapshot. |
| `field '<id>' has <n> values; expected <m>` | `LayeredUgridWriter::write` | A layered field must hold faces × layers values and a column field one per face. Capture the field from an item of the right shape. |
| `field '<id>' must be Float64 (staging conversion is not implemented yet)` | `LayeredUgridWriter::write` | The snapshot holds the field in another numeric kind. Capture it as Float64. |
| `this FVQual build has NetCDF support disabled (configure with -DFVQual_USE_NETCDF=ON)` | `LayeredUgridWriter::initialize`, `LayeredUgridWriter::write` | The build has no NetCDF. Rebuild with `-DFVQual_USE_NETCDF=ON`. |

### A.10.2 NetCDF failures

Each message is `<context>: <NetCDF error text>`. They arise when the output path cannot be created (missing permission, a read-only volume, a full disk) or the NetCDF library rejects a call. Check the path and the free space; the NetCDF text names the low-level cause.

| Context | Raised by | When |
| --- | --- | --- |
| `creating '<path>'` | `LayeredUgridWriter::initialize` | Creating the file (FVQual creates missing parent folders first and overwrites an existing file). |
| `defining dimensions`, `writing global attributes`, `defining mesh topology variable`, `writing mesh topology attributes` | `LayeredUgridWriter::initialize` | Writing the file header and the mesh topology. |
| `defining node coordinate variables`, `writing node coordinate units`, `defining node elevations`, `defining face-node connectivity`, `writing connectivity attributes` | `LayeredUgridWriter::initialize` | Defining the node coordinates, bed elevations and face connectivity. |
| `defining vertical coordinate variables`, `writing sigma coordinate attributes`, `writing interface sigma attributes`, `writing depth attributes`, `defining time variable`, `writing time attributes` | `LayeredUgridWriter::initialize` | Defining the sigma coordinate, bed depth and time axis. |
| `defining variable '<id>'`, `configuring storage for '<id>'`, `tagging '<id>' with mesh metadata`, `writing units of '<id>'`, `writing standard_name of '<id>'`, `linking '<id>' to the sigma coordinate` | `LayeredUgridWriter::initialize` | Defining each registered field. |
| `ending define mode`, `writing node coordinates`, `writing node elevations`, `writing face-node connectivity`, `writing vertical coordinate payloads` | `LayeredUgridWriter::initialize` | Writing the static mesh and coordinate data. |
| `appending a time level`, `writing '<id>'` | `LayeredUgridWriter::write` | Writing one snapshot. |
| `closing the file: <NetCDF error text>` | `LayeredUgridWriter::finalize` | Closing the file. |

## A.11 CE-QUAL-W2 Import {#fvq_engine_msg_w2}

These messages come from the readers of CE-QUAL-W2 inputs: the bathymetry file (`bth*.csv`), time-series files (`*.npt` with a Julian-day column), vertical-profile files (`vpr.npt`), and the conversion of the bathymetry into an FVQual mesh with storage curves. `fvqual run` and the C ABI do not read W2 files. The DeGray validation driver `fvqual-degray` reads them and prints `bathymetry: <message>` (bathymetry file), `mesh: <message>` (planned mesh), `hypsography: <message>` (planned storage curves), `profile: <message>` (initial profile) and `forcing: <message>` (`met.npt`, `qin_br1.npt`, `tin_br1.npt`, `qot_br1.npt`), then exits 1; it ignores read errors of the optional wind-sheltering file `wsc.npt`. `tests/test_w2bathymetry.cpp` exercises every function. Parse errors name the file and line: `<path>:<line>: <reason>`. @ref fvq_engine_ch2_w2 "Section 2.8" describes the formats.

### A.11.1 Bathymetry file (src/io/w2bathymetry.cpp)

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `cannot open bathymetry file '<path>'` | `W2Bathymetry::read` | The file does not exist or cannot be read. Check the path. |
| `<path>:<line>: the segment-index row lists no segments` | `W2Bathymetry::parse` | The row with an empty first field (the segment-index row) has no segment numbers after it. The number of filled entries on that row sets how many values every later row must have. |
| `<path>:<line>: '<label>' appears before the segment-index row` | `W2Bathymetry::parse` | A data row (`DLX`, `ELWS`, `PHI0`, `FRIC`, `LAYERH` or another label) comes before the segment-index row. Put the segment-index row first; `$` comment rows may precede it. |
| `<path>:<line>: <row>: expected <n> values, found <m>` | `W2Bathymetry::parse` through `readRow` | A row has fewer numeric values than there are segments. `<row>` is `DLX: `, `ELWS: `, `PHI0: `, `FRIC: ` or `layer widths: ` (a layer row after `LAYERH`). Give one value per segment; the reader stops at the first blank field after it has enough values. |
| `<path>:<line>: <row>: '<field>' is not a number` | `W2Bathymetry::parse` through `readRow` | A value on the row is not a number. `<row>` is as above. Correct the value. |
| `<path>:<line>: unknown row '<label>'` | `W2Bathymetry::parse` | A row before `LAYERH` has a label other than `DLX`, `ELWS`, `PHI0`, `FRIC` or `LAYERH` (labels are matched in any case). Remove the row or correct the label. |
| `<path>:<line>: layer thickness '<field>' is not a number` | `W2Bathymetry::parse` | The first field of a layer row (after `LAYERH`) is not a number. Each layer row is thickness, one width per segment, then the layer number. |
| `<path>:<line>: layer thickness must be positive` | `W2Bathymetry::parse` | A layer thickness is 0, negative or not a number. Use a positive thickness in m. |
| `<path>:<line>: a layer width is negative` | `W2Bathymetry::parse` | A width on a layer row is negative. Use 0 for a dry cell and positive widths in m elsewhere. |
| `<path>: no segments or no layers were read` | `W2Bathymetry::parse` | The file has no `DLX` row or no layer rows. Both are required; `ELWS` defaults to the bottom elevation, `PHI0` to 0 and `FRIC` to 0.03. |
| `<path>: every segment has zero width` | `W2Bathymetry::parse` | No segment has a positive width in any layer, so no column can be built. W2 pads each branch with zero-width segments; check that the real segments carry widths. |

### A.11.2 Mesh and storage curves from the bathymetry

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `no active segments to build a mesh from` | `W2Bathymetry::toMeshDefinition`, `W2Bathymetry::toLateralMeshDefinition`, `W2Bathymetry::toPlannedMeshDefinition` | The object holds no parsed bathymetry. Read a bathymetry file successfully first; a parsed file always has an active segment. |
| `segment <s> has no width at the initial water surface` | `W2Bathymetry::toMeshDefinition`, `W2Bathymetry::toLateralMeshDefinition`, `W2Bathymetry::toPlannedMeshDefinition` | The half-width at a segment boundary is not positive. Not reachable from a parsed file: the width at the surface falls back to the widest layer, which is positive for every active segment. |
| `lateralCells must be at least 1` | `W2Bathymetry::toLateralMeshDefinition`, `W2Bathymetry::applyLateralHypsography` | The lateral cell count is 0 or negative. In `fvqual-degray` it comes from `FVQUAL_LANES`; use 1 or more. |
| `the mesh has <n> columns but the bathymetry has <m> active segments` | `W2Bathymetry::applyHypsography` | The layered mesh was not built from this bathymetry's one-column-per-segment mesh. Build the mesh with `toMeshDefinition` from the same bathymetry. |
| `segment <s> has fewer than two wetted layers, so it has no storage curve` | `W2Bathymetry::applyHypsography` | Segment `<s>` has a positive width in only one layer, and a storage curve needs two samples. Give the segment widths in at least two layers, or remove it from the bathymetry. |
| `the mesh has <n> columns but <m> active segments at <lanes> cells wide needs <expected>` | `W2Bathymetry::applyLateralHypsography` | The layered mesh does not have segments × lateral cells columns. Build it with `toLateralMeshDefinition` using the same lateral cell count. |
| `segment <s> lane <l> has fewer than two wetted layers, so it has no storage curve; try fewer lateral cells` | `W2Bathymetry::applyLateralHypsography` | Lane `<l>` of segment `<s>` overlaps the wetted section in fewer than two layers. Use fewer lateral cells so each lane spans more of the section. |
| `the lateral plan covers <n> segments but the bathymetry has <m>` | `W2Bathymetry::toPlannedMeshDefinition` | The lateral plan was made for another bathymetry. Make the plan with `planLateralCells` on the same bathymetry. |
| `segment <s> lane <l> has no well-defined boundary span` | `W2Bathymetry::toPlannedMeshDefinition` | A boundary of lane `<l>` has fewer than two nodes in the lane's share of the width. A plan from `planLateralCells` always passes; only a hand-built plan with inconsistent lane counts reaches it. |
| `the mesh has <n> columns but the lateral plan describes <m>` | `W2Bathymetry::applyPlannedHypsography` | The layered mesh was not built from this plan. Build it from `toPlannedMeshDefinition` with the same plan. |
| `segment <s> lane <l> has no storage curve` | `W2Bathymetry::applyPlannedHypsography` | Lane `<l>` of segment `<s>` overlaps the wetted section in fewer than two layers. In `fvqual-degray` lower `FVQUAL_LANES` or raise `FVQUAL_MIN_CELL`. |

The storage-curve and mesh messages of A.8 can follow these (for example `hypsographic elevations must increase strictly`), with the same `hypsography: ` or `horizontal mesh: ` prefix in `fvqual-degray`.

### A.11.3 Time-series and vertical-profile files (src/io/w2timeseries.cpp)

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `cannot open time-series file '<path>'` | `W2TimeSeries::read` | The file does not exist or cannot be read. Check the path. |
| `<path>:<line>: a data row needs a Julian day and at least one value` | `W2TimeSeries::parse` | A numeric row holds only one number and the reader was not told the record width. Put the Julian day and at least one value on each row. |
| `<path>:<line>: file ended part way through a record: wanted <n> values, have <m>` | `W2TimeSeries::parse` | With a fixed record width (records wrapped across lines, as in `wsc.npt`), the file ended before the last record had all its values. Complete or remove the last record. |
| `<path>:<line>: expected the rest of a record, found text` | `W2TimeSeries::parse` | A wrapped record's continuation line contains text. Continuation lines must hold numbers only. |
| `<path>:<line>: record has <n> values but <m> were expected` | `W2TimeSeries::parse` | A wrapped record collected more values than the record width. Check the line breaks and the segment count. |
| `<path>:<line>: row has <n> values but the header named <m>` | `W2TimeSeries::parse` | A data row has a different number of values from the first data row (and from the header, when the header matched it). Give every row the same columns. |
| `<path>:<line>: Julian days must not go backwards` | `W2TimeSeries::parse` | A row's Julian day is earlier than the previous row's. Sort the rows by time; repeated days are accepted. |
| `<path>:<line>: no data rows` | `W2TimeSeries::parse` | The file has headers but no numeric rows. `<line>` is the last line number. |
| `cannot open vertical-profile file '<path>'` | `W2VerticalProfile::read` | The file does not exist or cannot be read. Check the path. |
| `<path>: no profiles found` | `W2VerticalProfile::parse` | No section header has a `T2I` or `C2I` tag as its second field, so no constituent profile was read. Check the section headers (`TEMP T2I ...`). |

## A.12 C ABI {#fvq_engine_msg_capi}

Every fallible C function returns an `FVQ_ErrorCode`; `FVQ_OK` (0) is success and the out-parameters are written only then. A failing call also stores a detail message in a buffer private to the calling thread, read with `fvq_last_error()`. A call that succeeds through the error plumbing clears that buffer, so `fvq_last_error()` returns an empty string after it; getters that cannot fail (`fvq_sim_time`, `fvq_mesh_face_count`, the destroy functions) leave the buffer untouched. The pointer `fvq_last_error()` returns is invalidated by the next fallible call on the same thread, so copy the text before calling again; `fvq_clear_error()` empties it. The C layer composes the messages listed below itself; every other detail is the engine layer's own message passed through unchanged, with the status code the C function assigns to that layer (see A.12.2). `fvq_error_message(code)` returns the static text in the table, never the detail. [Error definitions](../../../../include/fvqual/capi/fvqual_engine.h)

### A.12.1 Status codes

| Code | Value | `fvq_error_message()` text | Used for |
| --- | --- | --- | --- |
| `FVQ_OK` | 0 | `success` | The call succeeded; the detail buffer is empty. |
| `FVQ_ERR_NULL_ARGUMENT` | 1 | `a required argument was null` | A required handle, array or output pointer was NULL. |
| `FVQ_ERR_INVALID_ARGUMENT` | 2 | `an argument was out of range or inconsistent` | A count, index or value is out of range; also the code for engine failures while initializing, configuring or stepping. |
| `FVQ_ERR_MESH` | 3 | `mesh construction or validation failed` | The horizontal mesh or the layered mesh could not be built. |
| `FVQ_ERR_SIGMA` | 4 | `the vertical layering specification is invalid` | An `FVQ_SigmaSpec` was refused by `fvq_sigma_validate()` or `fvq_sim_create()`. |
| `FVQ_ERR_LIFECYCLE` | 5 | `the call was made out of order` | A call before or after `fvq_sim_initialize()` that needs the other state. |
| `FVQ_ERR_DRY_COLUMN` | 6 | `a column is dry; the 3-D mode requires every column wet` | `fvq_sim_initialize()` found a column whose water surface is at or below its bed. |
| `FVQ_ERR_SPECIES` | 7 | `species registration failed` | Species registration, the reaction deck, or a transfer species lookup failed. |
| `FVQ_ERR_FILE` | 8 | `a file could not be read or written` | A UGRID file or mesh package could not be read. |
| `FVQ_ERR_UNSUPPORTED` | 9 | `this build lacks the required feature` | NetCDF is disabled, a mesh package has a non-wall boundary, or a checkpoint cannot be taken. |
| `FVQ_ERR_ALLOCATION` | 10 | `out of memory` | `std::bad_alloc` was raised inside the call. |
| `FVQ_ERR_INTERNAL` | 11 | `an internal error occurred` | Any other C++ exception reached the C boundary. |

A value outside the enumeration gives `unrecognized error code`.

### A.12.2 Failures every entry point shares

Every function that allocates runs its body through `FVQual::CApi::guard`, which turns an escaping C++ exception into a status code so that no exception crosses into C. The trace functions (column, reactive and scalar) add a second wrapper, `checked`, that maps `std::invalid_argument` to `FVQ_ERR_INVALID_ARGUMENT` before `guard` sees it.

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `out of memory` | `FVQ_ERR_ALLOCATION` | `src/capi/capi_internal.hpp`, `guard` | An allocation failed inside the call, usually for a large mesh, layer count or trace. Reduce the problem size or the trace step limit. |
| `unknown error` | `FVQ_ERR_INTERNAL` | `src/capi/capi_internal.hpp`, `guard` | Something that is not a `std::exception` was thrown. No input causes this by design; report it with the call sequence. |
| `<exception text>` | `FVQ_ERR_INTERNAL` | `src/capi/capi_internal.hpp`, `guard` | A `std::exception` other than `std::bad_alloc` escaped the body. A `reaction_deck` member of `fvq_sim_configure_json()` that is not a string still arrives as `[json.exception.type_error.302] ...` with this code although it is an input error; malformed JSON text is `FVQ_ERR_INVALID_ARGUMENT` (below). |
| `configuration JSON does not parse: <library text>` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_configure_json` | The JSON text is malformed; the library's text says where. Fix the JSON. |

Engine messages pass through these functions unchanged, with the status shown:

| C function | Engine layer whose message is passed through | Status |
| --- | --- | --- |
| `fvq_mesh_create`, `fvq_mesh_create_channel`, `fvq_mesh_read_ugrid`, `fvq_mesh_read_package` | horizontal mesh build (@ref fvq_engine_msg_mesh "A.8") | `FVQ_ERR_MESH` |
| `fvq_mesh_read_ugrid`, `fvq_mesh_read_package` | the SDK's UGRID and mesh-package readers | `FVQ_ERR_FILE` |
| `fvq_sigma_validate` | sigma resolution (@ref fvq_engine_msg_mesh "A.8") | `FVQ_ERR_SIGMA` |
| `fvq_sim_add_species`, `fvq_sim_add_temperature`, `fvq_sim_add_age` | species registry (@ref fvq_engine_msg_transport "A.7") | `FVQ_ERR_SPECIES` |
| `fvq_sim_initialize` | layered mesh build (@ref fvq_engine_msg_mesh "A.8") | `FVQ_ERR_MESH`; a surface at or below a column's bed is found before the build and returned as `FVQ_ERR_DRY_COLUMN` with `column <c> has its surface at or below its bed; every column must be wet` |
| `fvq_sim_initialize` | solver initialization (@ref fvq_engine_msg_hydro "A.9") | `FVQ_ERR_DRY_COLUMN` for the solver's `column <c> is dry; …`, else `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_sim_initialize`, `fvq_sim_configure_json` | mesh roughness, operations configuration (@ref fvq_engine_msg_operations "A.5") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_sim_initialize`, `fvq_sim_configure_json` | reaction deck parse, species registration, configuration and compilation (@ref fvq_engine_msg_kinetics "A.6") | `FVQ_ERR_SPECIES` |
| `fvq_sim_step`, `fvq_sim_advance` | solver step (@ref fvq_engine_msg_hydro "A.9") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_sim_apply_inflow_frame` | interval transfer receiver (@ref fvq_engine_msg_inflows "A.4") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_sim_save_state`, `fvq_sim_restore_state` | solver checkpoints (@ref fvq_engine_msg_hydro "A.9") | `FVQ_ERR_UNSUPPORTED` (save), `FVQ_ERR_INVALID_ARGUMENT` (restore) |
| `fvq_sim_begin_reactive_trace`, `fvq_sim_begin_scalar_trace` | solver trace recording (@ref fvq_engine_msg_hydro "A.9") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_reactive_trace_*`, `fvq_sim_set_reaction_constant` | reactive trajectories and reaction constants (@ref fvq_engine_msg_kinetics "A.6", @ref fvq_engine_msg_transport "A.7") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_scalar_trace_*` | scalar trajectories (@ref fvq_engine_msg_transport "A.7") | `FVQ_ERR_INVALID_ARGUMENT` |
| `fvq_column_*` | thermal column traces (@ref fvq_engine_msg_hydro "A.9") | `FVQ_ERR_INVALID_ARGUMENT` |

### A.12.3 Sigma specification

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `sigma specification is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_engine.cpp`, `fvq_sigma_validate` | The `spec` pointer is NULL. Pass an `FVQ_SigmaSpec` filled by `fvq_sigma_default()`. |
| `unrecognized sigma distribution` | `FVQ_ERR_SIGMA` | `src/capi/capi_engine.cpp`, `FVQual::CApi::toNative` | `distribution` is not `FVQ_SIGMA_UNIFORM`, `FVQ_SIGMA_STRETCHED` or `FVQ_SIGMA_EXPLICIT`. Raised by `fvq_sigma_validate()` and `fvq_sim_create()`. Set one of the three. |
| `explicit layering needs at least two interfaces` | `FVQ_ERR_SIGMA` | `src/capi/capi_engine.cpp`, `FVQual::CApi::toNative` | `distribution` is `FVQ_SIGMA_EXPLICIT` and `interfaces` is NULL or `interfaceCount` is below 2. Supply the normalized interfaces from 0 (surface) to 1 (bed). |

`fvq_sim_create()` checks the translation above, and refuses a uniform or stretched specification with `layerCount` below 1 as `FVQ_ERR_SIGMA` (`layer count must be at least 1`). A specification that translates but does not resolve otherwise fails at `fvq_sim_initialize()` with the sigma message under `FVQ_ERR_MESH`; call `fvq_sigma_validate()` first to get `FVQ_ERR_SIGMA` instead.

### A.12.4 Meshes

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `mesh arrays and output must not be null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_create` | `nodeX`, `nodeY`, `faceOffsets`, `faceNodes` or `out` is NULL (`nodeZ` may be NULL). Pass every required array. |
| `face offsets must start at 0`, `face offsets must not decrease (face <f>)` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_create` | `faceOffsets` is not a CSR offset array; `faceOffsets[faceCount]` is the length of `faceNodes`, so it is checked before `faceNodes` is read. |
| `a mesh needs at least one face` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_create` | `nodeCount` is below 3 or `faceCount` is below 1. The same text covers both. Supply at least three nodes and one face. |
| `output handle is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_create_channel` | `out` is NULL. |
| `channel needs at least one column and positive extents` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_create_channel` | `columns` is below 1, or `length` or `width` is not positive (NaN counts as not positive). |
| `path and output must not be null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_read_ugrid` | `path` or `out` is NULL. `meshName` may be NULL to take the first 2-D mesh. |
| `this build has NetCDF support disabled; configure with -DFVQual_USE_NETCDF=ON` | `FVQ_ERR_UNSUPPORTED` | `src/capi/capi_mesh.cpp`, `fvq_mesh_read_ugrid` | FVQual was built without NetCDF. Rebuild with `-DFVQual_USE_NETCDF=ON`, or read a mesh package with `fvq_mesh_read_package()`. |
| `package path and output are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_read_package` | `path` or `out` is NULL. |
| `sigma reservoir requires surveyed or explicit synthetic bed elevations` | `FVQ_ERR_MESH` | `src/capi/capi_mesh.cpp`, `fvq_mesh_read_package` | The package's elevation kind is not `bed-elevation` (for example `terrain-elevation`). Re-import the mesh with `--elevation-kind bed-elevation` when its z values are the reservoir bed. |
| `package has an unmapped non-wall boundary` | `FVQ_ERR_UNSUPPORTED` | `src/capi/capi_mesh.cpp`, `fvq_mesh_read_package` | The package declares a boundary whose type is not `WALL`. The C ABI refuses such packages at read time. Mark the boundary `WALL` (or remove it) in the package and declare the opening through `open_boundaries` in `fvq_sim_configure_json()`, or run the case through the component, where `open_boundaries` maps the imported boundary. |
| `mesh is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_face_geometry` | The mesh handle is NULL. The output arrays may each be NULL. |
| `buffer length must equal the face count` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_face_geometry` | `count` differs from `fvq_mesh_face_count()`. Size the buffers to the face count. |
| `mesh and bed array must not be null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_set_bed` | The mesh handle or `bed` is NULL. |
| `bed length must equal the face count` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_mesh.cpp`, `fvq_mesh_set_bed` | `count` differs from the face count. Pass one bed elevation (m, positive up) per face. |

### A.12.5 Simulation lifecycle and stepping

Calls that need the simulation in a given state compose their message from the operation name and the state, in `requireState`:

- `<operation> requires an initialized simulation` (`FVQ_ERR_LIFECYCLE`): the call needs `fvq_sim_initialize()` to have succeeded first. `<operation>` is `reading scalar state` (`fvq_sim_scalar_snapshot`), `reading a budget` (`fvq_sim_budget_value`), `step` (`fvq_sim_step`) or `advance` (`fvq_sim_advance`).
- `<operation> must be called before initialize` (`FVQ_ERR_LIFECYCLE`): the call configures the simulation and is refused once it is initialized. `<operation>` is `configuring operations` (`fvq_sim_configure_json`), `adding a species` (`fvq_sim_add_species`), `adding temperature` (`fvq_sim_add_temperature`), `adding water age` (`fvq_sim_add_age`), `setting the initial surface` (`fvq_sim_set_initial_surface`) The message adds `, and the simulation is already initialized`. A second `fvq_sim_initialize()` reads `the simulation is already initialized`; create a new simulation to start over.

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `simulation handle is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `requireState` | The simulation handle passed to a lifecycle-checked call is NULL. |
| `mesh, sigma, and output are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_create` | `mesh`, `sigma` or `out` is NULL. `options` may be NULL for the defaults. |
| `species id is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_add_species` | `id` is NULL. Registry refusals (empty or duplicate id) pass through with `FVQ_ERR_SPECIES`. |
| `elevation array is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_set_initial_surface` | `elevation` is NULL. |
| `surface length must equal the column count` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_set_initial_surface` | `count` differs from the mesh face count. Pass one water-surface elevation (m) per column. |
| `snapshot arrays are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_scalar_snapshot` | `values`, `volumes` or `interfaces` is NULL. |
| `snapshot species or dimensions differ` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_scalar_snapshot` | `species` is not a registered index, `cells` differs from `fvq_sim_cell_count()`, or `interfaceCount` differs from the layered mesh's interface slot count, columns times (layers + 1). |
| `simulation and output must not be null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_diagnostics`, `fvq_sim_species_mass` | The simulation or the output pointer is NULL. |
| `diagnostics require an initialized simulation` | `FVQ_ERR_LIFECYCLE` | `src/capi/capi_sim.cpp`, `fvq_sim_diagnostics` | Called before `fvq_sim_initialize()` succeeded. |
| `species mass requires an initialized simulation` | `FVQ_ERR_LIFECYCLE` | `src/capi/capi_sim.cpp`, `fvq_sim_species_mass` | Called before `fvq_sim_initialize()` succeeded. |
| `species index is out of range` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_species_mass` | `species` is negative or not below `fvq_sim_species_count()`. |
| `invalid species index` | `FVQ_ERR_INVALID_ARGUMENT` (detail only; returns NULL) | `src/capi/capi_sim.cpp`, `fvq_sim_species_id` | The handle is NULL or `species` is out of range. The function returns NULL; read the detail with `fvq_last_error()`. |

`fvq_sim_initialize()` can be called again after it fails: it resets the solver before rebuilding. A failed initialize leaves the simulation uninitialized, so fix the cause (for example the initial surface) and retry on the same handle.

### A.12.6 Operations configuration and budgets

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `configuration JSON is required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_configure_json` | `json` is NULL. Pass one JSON object whose members are the operations sections and, optionally, `reaction_deck` text. |
| `reaction species already registered; configure the reaction deck once` | `FVQ_ERR_LIFECYCLE` | `src/capi/capi_sim.cpp`, `fvq_sim_configure_json` | An earlier `fvq_sim_configure_json()` on this handle carried a `reaction_deck`; any later call is refused, with or without a deck. Put the deck and every operations section in one configuration object. |
| `budget name and value are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_budget_value` | `name` or `value` is NULL. |
| `unknown budget quantity` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_sim.cpp`, `fvq_sim_budget_value` | `name` is not one of the budget names the solver reports. Use the component's `budget_*` output names (for example `budget_water_initial`, `budget_heat_residual`, `budget_<species>_reaction`). |

`fvq_sim_configure_json()` validates the configuration on a scratch layered mesh and solver built from the current sigma specification, initial surface and registry, and changes nothing when that fails. There a layered-mesh failure is reported as `FVQ_ERR_MESH` (a dry column included) and a solver-initialization failure as `FVQ_ERR_INVALID_ARGUMENT`, unlike `fvq_sim_initialize()`, which reports both as `FVQ_ERR_DRY_COLUMN` when the column is dry.

### A.12.7 Coupling and checkpoints

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `simulation is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_coupling.cpp`, `ready` | The simulation handle is NULL in a coupling or checkpoint call. |
| `coupling/replay requires initialized simulation` | `FVQ_ERR_LIFECYCLE` | `src/capi/capi_coupling.cpp`, `ready` | `fvq_sim_apply_inflow_frame`, `fvq_sim_transfer_species_receipt`, `fvq_sim_save_state`, `fvq_sim_restore_state` or `fvq_sim_release_state` was called before `fvq_sim_initialize()` succeeded. |
| `transfer ID, receipt and transfer buffer are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | `transferId` or `receipt` is NULL, or `count` is positive and `transfers` is NULL. |
| `negative transfer count` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | `count` is below 0. Pass 0 for an interval with no inflow. |
| `invalid species count/buffer` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | A transfer's `speciesCount` is negative, or positive with `species` NULL. |
| `invalid inflow placement` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | A transfer's `placement` is outside `FVQ_INFLOW_UNIFORM` … `FVQ_INFLOW_DENSITY_MATCHED`. |
| `species ID is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | An `FVQ_InflowSpecies` entry has a NULL `id`. |
| `duplicate transfer species ID` | `FVQ_ERR_SPECIES` | `src/capi/capi_coupling.cpp`, `fvq_sim_apply_inflow_frame` | One transfer lists the same species twice. Give each species one entry with its total mass in kg. |
| `receipt identity and output are required` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_transfer_species_receipt` | `transferId`, `speciesId` or `acceptedKg` is NULL. |
| `no transfer receipts` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_transfer_species_receipt` | No frame has been applied to this simulation, or the last restore went back to a checkpoint taken before the first frame. |
| `transfer/species receipt not found` | `FVQ_ERR_SPECIES` | `src/capi/capi_coupling.cpp`, `fvq_sim_transfer_species_receipt` | No accepted transfer has `transferId`, or that transfer carried no mass entry for `speciesId`. |
| `checkpoint output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_save_state` | `token` is NULL. |
| `invalid checkpoint token` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_restore_state` | The token was not issued by `fvq_sim_save_state()` on this simulation, or it was released. Tokens are in-memory and belong to one handle. |
| `invalid or released checkpoint token` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_coupling.cpp`, `fvq_sim_release_state` | The token is unknown to this simulation or was already released. |

### A.12.8 Thermal column traces

`fvq_column_create()` reads one JSON object; JSON library errors (malformed text, a string where a number belongs) arrive with `FVQ_ERR_INVALID_ARGUMENT` and the library's `[json.exception...]` text.

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `thermal configuration and output handle are required` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | `configuration` or `out` is NULL. This NULL case uses the invalid-argument code. |
| `thermal configuration must be an object` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `known` | The configuration, its `weather_constants` member or its `parameters` member is not a JSON object. |
| `unsupported thermal setting: <key>` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `known` | A key is not recognized. The top level accepts `layers`, `depth_m`, `surface_area_m2`, `bed_area_fraction`, `dt_s`, `duration_s`, `checkpoint_stride`, `initial`, `parameters` and `weather_constants`; `weather_constants` accepts `albedo`, `surface_absorption`, `water_emissivity`, `longwave_reflection`, `pressure_pa`, `wind_exponent`, `wind_height_m`, `evaporation_height_m`, `wind_roughness_m`, `psychrometric` and `air_density_kg_m3`; `parameters` accepts the names the column trace declares (listed in the handle's metadata). Correct the spelling. |
| `column counts must be integers` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | `layers` or `checkpoint_stride` is present and not a JSON integer. |
| `column geometry and time settings must be numeric` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | `depth_m`, `surface_area_m2`, `bed_area_fraction`, `dt_s` or `duration_s` is present and not a number. |
| `nonfinite weather constant` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | A `weather_constants` value is infinite (a JSON number beyond the double range). A non-numeric value fails earlier with the JSON library's type error. |
| `weather constant outside physical range` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | `albedo`, `surface_absorption`, `water_emissivity` or `longwave_reflection` is outside [0, 1]; `pressure_pa`, `air_density_kg_m3`, `wind_height_m` or `evaporation_height_m` is not positive; `wind_exponent` is below 1; or `psychrometric` or `wind_roughness_m` is negative. |
| `column parameters must be numeric` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_create` | A `parameters` value is not a number. |
| `thermal column handle is null` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `column` | The trace handle passed to `fvq_column_size`, `fvq_column_baseline`, `fvq_column_evaluate`, `fvq_column_jvp` or `fvq_column_vjp` is NULL. |
| `column size output is null` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `fvq_column_size` | `out` is NULL. |
| `thermal column array or dimensions invalid` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_column.cpp`, `array` | An array is NULL or its length differs from the trace: state arrays need the state size, parameter arrays the parameter count, `times` the time count, and trajectories (`y`) the state size times the time count. Read the sizes with `fvq_column_size()`. |
| `column is null` | `FVQ_ERR_NULL_ARGUMENT` (detail only; returns NULL) | `src/capi/capi_column.cpp`, `fvq_column_metadata` | The trace handle is NULL. |

### A.12.9 Reactive traces

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `reactive recording requires initialized simulation and limit 1..10000` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `fvq_sim_begin_reactive_trace` | The handle is NULL, the simulation is not initialized, or `limit` is outside 1 to 10000 steps. |
| `initialized simulation required` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `src/capi/capi_differentiation.cpp`; `fvq_sim_end_reactive_trace`, `fvq_sim_end_scalar_trace` | The handle is NULL or the simulation is not initialized. |
| `begin reactive recording before capture` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `fvq_sim_capture_reactive_trace` | The handle or `out` is NULL, the simulation is not initialized, or no reactive trace has been started. Call `fvq_sim_begin_reactive_trace()`, step, then capture. |
| `reactive trace is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_reactive.cpp`, `trace`, `fvq_reactive_trace_metadata` | The trace handle is NULL (`fvq_reactive_trace_metadata` returns NULL and sets only the detail). |
| `reactive size output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_reactive.cpp`, `fvq_reactive_trace_size` | `out` is NULL. |
| `reactive trace array is null or has the wrong length` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `array` | An array length differs from the trace, or a nonempty array is NULL: initial states need cells times traced species, parameters the constant count, state histories the initial size times steps plus one, and `times` steps plus one. Read the sizes with `fvq_reactive_trace_size()`. |
| `peak tape node output is null` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `fvq_reactive_trace_vjp` | `peak` is NULL. |
| `initialized simulation and constant name required` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_reactive.cpp`, `fvq_sim_set_reaction_constant` | The handle or `name` is NULL, or the simulation is not initialized. The reaction network's refusal of an unknown name or a nonfinite value passes through with the same code. |

### A.12.10 Scalar traces and kernels

| Message | Status | Raised by | Cause and fix |
| --- | --- | --- | --- |
| `scalar recording requires initialized simulation and step limit 1..10000` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_sim_begin_scalar_trace` | The handle is NULL, the simulation is not initialized, or `limit` is outside 1 to 10000. |
| `begin scalar recording before capturing an owned trace` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_sim_capture_scalar_trace` | The handle or `out` is NULL, the simulation is not initialized, or no scalar trace has been started. |
| `scalar trace is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `trajectory` | The trace handle passed to `fvq_scalar_trace_size`, `_baseline`, `_evaluate`, `_jvp` or `_vjp` is NULL. |
| `trace size output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_scalar_trace_size` | `out` is NULL. |
| `scalar trace array is null or has the wrong length` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `array` | An array length differs from the trace, or a nonempty array is NULL: `initial` needs the cell count, `sources` the source count, states the cell count times steps plus one, and `times` steps plus one. Read the sizes with `fvq_scalar_trace_size()`. |
| `diffusion cotangent output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_scalar_trace_vjp` | `scale` is NULL. |
| `invalid trace source index` | `FVQ_ERR_INVALID_ARGUMENT` (detail only; returns NULL) | `src/capi/capi_differentiation.cpp`, `fvq_scalar_trace_source_id` | The handle is NULL or `source` is outside 0 to the source count minus one. |
| `kernel input/output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_value` | `x` or `value` is NULL. |
| `kernel direction/output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_jvp` | `x`, `direction` or `product` is NULL. |
| `kernel cotangent/output is null` | `FVQ_ERR_NULL_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_vjp` | `x` or `inputCotangent` is NULL. |
| `invalid kernel or input count` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | `kernel` is not `FVQ_KERNEL_DECAY`, `FVQ_KERNEL_COLUMN_HEAT` or `FVQ_KERNEL_MIX`, or `count` differs from its input count (3, 6 and 4). |
| `kernel inputs must be finite` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | An input is NaN or infinite. |
| `negative decay rate or duration` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | Decay kernel: the rate (1/s, `x[1]`) or the duration (s, `x[2]`) is negative. |
| `heat kernel requires positive depth, density and heat capacity` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | Column-heat kernel: the duration (`x[2]`) is negative, or the depth (m, `x[3]`), density (kg/m³, `x[4]`) or heat capacity (J/(kg K), `x[5]`) is not positive. |
| `mix kernel requires nonnegative volumes and positive total` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | Mix kernel: the resident volume (`x[0]`) or the incoming volume (`x[2]`, m³) is negative, or their sum is not positive. |
| `kernel value overflows` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | The kernel value is not finite for finite inputs. Scale the inputs. |
| `kernel derivative overflows` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `evaluate` | A partial derivative is not finite. |
| `nonfinite tangent` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_jvp` | A `direction` entry is NaN or infinite. |
| `tangent product overflows` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_jvp` | The Jacobian-vector product is not finite. |
| `nonfinite cotangent` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_vjp` | `outputCotangent` is NaN or infinite. |
| `cotangent product overflows` | `FVQ_ERR_INVALID_ARGUMENT` | `src/capi/capi_differentiation.cpp`, `fvq_kernel_vjp` | A gradient entry times the cotangent is not finite. |

## A.13 DeGray Validation Driver {#fvq_engine_msg_degray}

`fvqual-degray` runs CE-QUAL-W2's DeGray Reservoir example (1980, Julian day 64.5 to 358.7) through the engine directly, without a composition: W2 bathymetry from `bth1.csv`, the initial temperature profile from `vpr.npt`, meteorology from `met.npt` with computed solar radiation, the branch inflow and outflow records (`qin_br1.npt`, `tin_br1.npt`, `qot_br1.npt`) and, when present, wind sheltering from `wsc.npt`. It is the driver behind `verification/degray/`. The command line is positional:

```text
fvqual-degray <w2-input-directory> [<output-directory> [<end-day> [kepsilon [<diagnostic>]]]]
```

`<w2-input-directory>` may instead come from `FVQUAL_DEGRAY_DIR`. `<output-directory>` defaults to the current directory and is created once the inputs have been read and checked; `<end-day>` defaults to 358.7. A fourth argument `kepsilon` selects the k-epsilon closure (anything else keeps Richardson damping). The fifth argument selects one diagnostic variant: `nohyps`, `nomix`, `scalar_nomix`, `viscosity_nomix`, `nowind` or `nosources`. Environment variables tune the run: `FVQUAL_LANES` (lateral cells per segment, at least 1), `FVQUAL_LAYERS` (sigma layers, at least 4, default 30), `FVQUAL_MIN_CELL` (minimum lateral cell width, m), `FVQUAL_MAX_DT` (maximum step, s, default 300), `FVQUAL_OUTLET_ELEVATION` (selective point withdrawal at that elevation, m), `FVQUAL_HEAT_AUDIT` (0 or 1) and `FVQUAL_TRACE_COLUMN` (column index for `degray_trace.csv`); invalid `FVQUAL_LANES`, `FVQUAL_LAYERS` and `FVQUAL_MIN_CELL` values are ignored without a message. Errors go to standard error and the program exits with status 1; progress lines go to standard output. Messages that carry a `<message>` pass through the W2 readers (@ref fvq_engine_msg_w2 "A.11"), the mesh builders (@ref fvq_engine_msg_mesh "A.8"), the species registry (@ref fvq_engine_msg_transport "A.7") or the solver and sources (@ref fvq_engine_msg_hydro "A.9", @ref fvq_engine_msg_operations "A.5").

| Message | Raised by | Cause and fix |
| --- | --- | --- |
| `usage: fvqual-degray <W2 DeGray InputFiles directory> …` | `apps/degray/main.cpp`, `main` | No input directory was given and `FVQUAL_DEGRAY_DIR` is unset. Give the W2 DeGray `InputFiles` directory. |
| `end day must be a number in (64.5, 358.7], got '<text>'` | `apps/degray/main.cpp`, `main` | The third argument is not a number (all of it: `12x` is refused) above 64.5 and at most 358.7. |
| `FVQUAL_LAYERS must be an integer of at least 4, got '<text>'`, `FVQUAL_LANES must be an integer of at least 1, got '<text>'` | `apps/degray/main.cpp`, `environmentInteger` | The variable is set to something else. Unset it for the default. |
| `FVQUAL_MIN_CELL must be a nonnegative number, got '<text>'` | `apps/degray/main.cpp`, `main` | The variable is not a number of at least 0. |
| `FVQUAL_MAX_DT must be finite and positive` | `apps/degray/main.cpp`, `main` | `FVQUAL_MAX_DT` is not a complete number, or is not positive. Set seconds, for example `FVQUAL_MAX_DT=120`. |
| `FVQUAL_OUTLET_ELEVATION must be above the bottom datum` | `apps/degray/main.cpp`, `main` | `FVQUAL_OUTLET_ELEVATION` is not a complete number or is at or below the DeGray bottom elevation, 66.35 m. |
| `bathymetry: <message>` | `apps/degray/main.cpp`, `main` | `bth1.csv` could not be read or parsed, for example `bathymetry: cannot open bathymetry file '<directory>/bth1.csv'`. Check the input directory. |
| `mesh: <message>` | `apps/degray/main.cpp`, `main` | The planned lateral layout of the bathymetry could not be turned into a mesh definition. Check `FVQUAL_LANES` and `FVQUAL_MIN_CELL`. |
| `horizontal mesh: <message>` | `apps/degray/main.cpp`, `main` | The horizontal mesh built from the bathymetry was refused. |
| `<dry> of <faces> columns are above the initial pool; the internal mode requires every column wet (F3.4)` | `apps/degray/main.cpp`, `main` | `<dry>` columns have a bed at or above the initial water surface from the bathymetry file. The layered solver has no wetting and drying; use bathymetry whose active segments are wet at the start. |
| `layered mesh: <message>` | `apps/degray/main.cpp`, `main` | The sigma layering could not be extruded (for example `FVQUAL_LAYERS` resolves to an unusable layering). |
| `hypsography: <message>` | `apps/degray/main.cpp`, `main` | The W2 width-by-layer curves could not be applied as storage curves. Run with the `nohyps` variant to isolate the geometry. |
| `surface: <message>` | `apps/degray/main.cpp`, `main` | Resetting every column to the initial surface failed after the hypsography was applied. |
| `profile: <message>` | `apps/degray/main.cpp`, `main` | `vpr.npt` could not be read. A profile whose length differs from the wet layer count is not reported: the driver interpolates it over the depth instead. |
| `registry: <message>` | `apps/degray/main.cpp`, `main` | Registering temperature failed. No input causes this. |
| `forcing: <message>` | `apps/degray/main.cpp`, `main` | `met.npt`, `qin_br1.npt`, `tin_br1.npt` or `qot_br1.npt` is missing or malformed. A missing `wsc.npt` is not an error. |
| `wind sheltering (wsc.npt): <message>` | `apps/degray/main.cpp`, `main` | `wsc.npt` is present but could not be read; the message is the reader's (A.11). Fix the file or remove it to run without sheltering. |
| `forcing does not cover requested simulation interval` | `apps/degray/main.cpp`, `main` | One of the four forcing files starts after day 64.5 or ends before the end day. Lower the end day or extend the records. |
| `wind sheltering does not cover requested interval` | `apps/degray/main.cpp`, `main` | `wsc.npt` was read but does not span day 64.5 to the end day. |
| `meteorology requires TAIR, TDEW, WIND, CLOUD and PHI` | `apps/degray/main.cpp`, `main` | `met.npt` lacks one of these columns. |
| `FVQUAL_HEAT_AUDIT must be 0 or 1` | `apps/degray/main.cpp`, `main` | `FVQUAL_HEAT_AUDIT` is set to another value. |
| `solver: <message>` | `apps/degray/main.cpp`, `main` | The internal-mode solver refused the layered mesh, state or options. |
| `sources: <message>` | `apps/degray/main.cpp`, `main` | The tributary inflow or the dam release could not be added to a head or dam column. |
| `cannot open DeGray output files` | `apps/degray/main.cpp`, `main` | `degray_daily.csv`, `degray_profiles.csv`, `degray_field.csv`, `degray_budgets.csv` or, with `FVQUAL_HEAT_AUDIT=1`, the heat audit file could not be created in the output directory. Check that the directory is writable. |
| `wind sheltering: <message>` | `apps/degray/main.cpp`, `main` | The sheltered per-column wind speeds were refused during the run. |
| `discharge: <message>` | `apps/degray/main.cpp`, `main` | Setting a day's inflow or release on a source failed. |
| `inflow temperature: <message>` | `apps/degray/main.cpp`, `main` | Setting the inflow temperature on a head lane failed. |
| `step failed on day <day>: <message>` | `apps/degray/main.cpp`, `main` | The solver step from Julian day `<day>` failed; the message is the solver's. Reduce `FVQUAL_MAX_DT` or use a diagnostic variant to isolate the process. |
| `warning: the barotropic time-step floor bound at day <day>; the Courant condition was violated and the results after this point are not trustworthy` | `apps/degray/main.cpp`, `main` | Printed once, the first time the external mode clamped its step up to its floor. The run continues. Treat results after `<day>` as invalid; reduce `FVQUAL_LANES` or raise `FVQUAL_MIN_CELL` so no column is too narrow for the floor. |

Progress lines on standard output:

| Message | Meaning |
| --- | --- |
| `mixing: k-epsilon closure` or `mixing: Richardson damping` | The vertical mixing closure selected by the fourth argument. |
| `DeGray: <columns> columns x <layers> layers, surface <m> m, volume <m3> m3, area <m2> m2` | The grid and the initial pool (format `DeGray: %lld columns x %d layers, surface %.2f m, volume %.4g m3, area %.4g m2`). |
| `wind sheltering: wsc.npt, <segments> segments, <value> at the dam` | `wsc.npt` was read; the dam segment's coefficient at the start day is shown (format `wind sheltering: wsc.npt, %d segments, %.2f at the dam`). |
| `wind sheltering: none (no wsc.npt) - full open-water stress` | `wsc.npt` is absent; wind speed is used unscaled. |
| `report day <day> (<steps> steps)` | A daily report was written (format `report day %.5f (%lld steps)`). |
| `ran <steps> internal steps to day <day>; wrote degray_daily.csv, degray_profiles.csv and degray_final_profile.csv to <directory>` | The run finished (format `ran %lld internal steps to day %.2f; wrote degray_daily.csv, degray_profiles.csv and degray_final_profile.csv to %s`). |

After the last line the program writes `driver.json`. When any output stream (daily, profiles, field, budgets, final profile, summary, momentum audit or heat audit) is in a failed state it prints `writing <directory>/<file> failed` for each and exits 1.
