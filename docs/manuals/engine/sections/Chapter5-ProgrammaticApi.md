@page fvq_engine_ch5_api CHAPTER 5 - Programmatic Interfaces: Component, C API and Python

@tableofcontents

FVQual can be driven three ways: as a HydroCouple model component inside a composition (which is
what `fvqual run` does), through its C ABI, or from Python through bindings to that ABI. All three
run the same native solver; they differ in who owns the clock, how inputs arrive and what can be
inspected. This chapter describes each interface's contract. The inputs themselves are described in
@ref fvq_engine_ch2_input_file "Chapter 2", the files and reports in
@ref fvq_engine_ch3_files "Chapter 3" and @ref fvq_engine_ch4_reports "Chapter 4", and the
equations in the @ref fvq_hydrodynamics_reference_manual "Hydrodynamics" and
@ref fvq_quality_reference_manual "Water Quality" reference manuals.

## 5.1 Choosing an Interface

| Interface | Use it to | Who owns the clock | Contract |
| --- | --- | --- | --- |
| `fvqual run <composition>` | Run a reservoir case from a composition document and record its output | The time-stepped workflow, one coupling interval per update | Arguments come from the document; writers record outputs; a run manifest is written |
| HydroCouple component `fvqual.component` | Couple FVQual with other model components (SWMM, a weather source) under a HydroCouple scheduler, or host it in HydroCoupleComposer | The host workflow | Arguments are set before `initialize()`; inputs are connected before `prepare()`; each `update()` advances one coupling interval |
| C ABI (`include/fvqual/capi/`) | Drive an owned simulation from C, C++ or another language; inspect state arrays; record derivative traces | The caller (`fvq_sim_step`, `fvq_sim_advance`) | Opaque handles, error codes, SI units, C89 declarations |
| Python package `fvqual` (`python/fvqual/`) | Script simulations, ensembles, finite differences and derivative products | The caller | Context-managed handles over the C ABI; no interpreter callbacks inside the solver |

Use the component when FVQual exchanges data with other models during a run, the C ABI when a
program needs the state arrays or derivative traces directly, and Python for analysis around many
runs. A composition run and a C ABI run of the same configuration use the same solver code.

## 5.2 The HydroCouple Component {#fvq_engine_ch5_component}

### 5.2.1 Identity and loading

| Property | Value |
| --- | --- |
| Component info ID | `fvqual.component` (`src/component/fvqualcomponentinfo.cpp`) |
| Implementation | `FVQual::Component::FVQualComponent` (`src/component/fvqualcomponent.cpp`) |
| Plugin library | `fvqual-component` built as a loadable module from `src/component/fvqualplugin.cpp`: `libfvqual-component.dylib` (macOS), `libfvqual-component.so` (Linux), `fvqual-component.dll` (Windows) |
| Core library | `fvqual-core` (`libfvqual-core.dylib`, `.so`, or `fvqual-core.dll`), which the plugin, the runner and the Python bindings link or load |
| Capabilities | `Checkpointing` always; `Differentiable` when conditional species derivatives are configured |

A HydroCouple host (HydroCoupleComposer, or any program using the HydroCouple SDK's plugin loader)
loads the plugin and creates components from its component info. `fvqual run` does not load the
plugin: it links the component and creates it through the SDK's `ModelInitializer` for every
component block whose `info.component_info_id` is `fvqual.component`
(`apps/fvqual/runcommand.cpp`). The composition document is therefore the same in both cases.

### 5.2.2 Arguments

The component's arguments are listed, with their shapes, units, defaults and validation, in
@ref fvq_engine_ch2_arguments "Section 2.2"; the operations sections (`meteorology`, `sources`,
`structures`, `outlet_groups`, `open_boundaries`, `internal_transfers`, `reaction_deck`) in
@ref fvq_engine_ch2_forcing "Section 2.4", @ref fvq_engine_ch2_operations "Section 2.5" and
@ref fvq_engine_ch2_reaction_deck "Section 2.6". Arguments are read in `initialize()`; changing
them afterwards requires initializing again.

### 5.2.3 Inputs

| Input ID | Shape and units | Behavior |
| --- | --- | --- |
| `air_temperature` | One value per horizontal column, degrees Celsius | When a provider is connected and the solver's meteorology is enabled, the component reads it at every update and applies it column by column, in preference to the `met_air_temperature` series. In a composition only a non-empty `met_air_temperature` series enables meteorology (`prepare()`), so a wired input alone has no effect; an embedder can enable it through the C++ solver. A non-empty `meteorology` operations section cannot be combined with either: `prepare()` fails with `Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.` |
| `integrated_inflows` | One file-typed value carrying `hydrocouple.integrated-inflow/1.0` transfer frames | Live water, heat and species transfers already debited by the donor (for example SWMM): elapsed seconds, m³, joules relative to 0 °C and kilograms. Each update applies the frame for its interval atomically and records a receipt. See @ref fvq_engine_ch2_inflows "Section 2.7". |

### 5.2.4 Outputs

| Output ID | Kind | Values | Units |
| --- | --- | --- | --- |
| `temperature` | Layered mesh output | One value per cell (column × layer) | °C |
| `velocity_x`, `velocity_y` | Layered mesh output | Cell velocity along the mesh reference axes | m/s |
| `cell_volume` | Layered mesh output | Cell water volume | m³ |
| one output per registered species (its ID) | Layered mesh output | Cell concentration; water age in days | species units (kg/m³ for conservative species), days for age |
| `eta`, `water_depth` | Column output | Water-surface elevation and depth per column | m |
| `water_volume`, `heat_inventory` | Scalar | Domain water volume; heat relative to 0 °C | m³, J |
| `accepted_water`, `accepted_heat`, `accepted_<species>` | Scalar | Cumulative amounts accepted from coupled transfers | m³, J, kg |
| `inventory_<species>` | Scalar | Domain inventory of a transported species | kg |
| `budget_water_*`, `budget_heat_*`, `budget_<species>_*` | Scalar | Process budget terms: initial inventory, residual, and inflows and outflows by origin (`source`, `structure`, `boundary`, `coupled`, `transfer`); heat also by surface process (`shortwave`, `longwave_in`, `back_radiation`, `latent`, `sensible`, `prescribed`) and `settling`/`reaction` | m³, J or kg |
| `accepted_transfer_id` | Scalar text | ID of the last accepted coupled transfer | — |

What each budget term contains, and how the residual closes, is in
@ref fvq_engine_ch4_reports "Chapter 4".

### 5.2.5 Lifecycle

| Call | What the component does |
| --- | --- |
| `initialize()` | Reads every argument: geometry, reservoir settings, species and reaction constants (`initializeArguments`). Problems found here fail the component with the first message. |
| `validate()` | Returns configuration problems (`configurationProblems`), for example `model epoch and horizon must be finite Julian days`, `layer count must be at least 1`, `coupling interval must be positive`, `coupling interval exceeds the end time, …`, `inflow series horizon must equal the configured end time` and `inflow column is outside the configured mesh`. Appendix A lists them all. |
| `prepare()` | Builds the horizontal mesh from the `mesh` argument, or a rectangular basin from the geometry arguments when no mesh is given; sets the initial surface (from the mesh package's initial depths, overridden by `initial_surface_elevation_m`), which must lie above the bed in every face; builds the layered mesh; registers species; sets initial temperature and velocities; initializes the solver; and configures operations, kinetics and derivatives. Each failure sets `Failed` with a message naming the step, for example `building the horizontal mesh: <reason>`, `initial water surface must lie above bed in every face`, `configuring reservoir operations: <reason>` or `configuring kinetics: <reason>`. |
| `update()` | Advances one coupling interval, `min(coupling_interval_s, duration_s − elapsed)`: applies reaction-parameter changes and input values, applies the live or recorded inflow frame for the interval (or advances the solver alone), and publishes the outputs. The status becomes `Updated`, or `Done` at the end of the run. A solver failure sets `Failed` with `advancing the solver: <reason>`; `update()` before `prepare()` fails with `update() called before prepare()`. |
| `finish()` | Marks the component `Finished` and no longer prepared, so a later `update()` fails until it is prepared again; outputs keep their last published values. |

Internally the solver subcycles each coupling interval with its own stable time steps (bounded by
`maximum_time_step_s`); the coupling interval only sets when data are exchanged and outputs
published.

### 5.2.6 Time

The component reports a simulation period from the epoch (`epoch_julian_day`) to the epoch plus
`duration_s`, and the next exchange time as the current time plus the coupling interval. Operations
schedules use elapsed seconds from the start of the run; calendar-based inputs connected from other
components are aligned through the epoch, so set it before connecting them.

### 5.2.7 Checkpoints

The component implements HydroCouple checkpointing in memory. `saveState` requires a prepared
component in `Updated` or `Done` status (otherwise it fails with `checkpoint requires a prepared
Updated or Done component`) and returns a token; `restoreState` returns the solver, the coupling
receipt ledger and the transfer position to that state and may be called repeatedly;
`releaseState` frees it. Tokens belong to one prepared component and are not restart files.

## 5.3 The C ABI {#fvq_engine_ch5_capi}

### 5.3.1 Conventions

- Every quantity is SI: meters, seconds, kilograms, degrees Celsius. There is no unit switch.
- Declarations are C89 (CI compiles the headers with `-std=c89 -pedantic-errors`); include
  `fvqual/capi/fvqual_sim.h` and the headers of the features you use.
- Objects are opaque handles created by a `*_create` (or reader) function and released by the
  matching `*_destroy`; passing NULL to a destroy function does nothing. Value structs
  (`FVQ_SigmaSpec`, `FVQ_Options`, transfer and size records) carry no ownership.
- Functions that can fail return an `FVQ_ErrorCode`; outputs are left untouched on error.
  `fvq_error_message(code)` gives the static description, `fvq_last_error()` the detailed message of
  the most recent failure on the calling thread, `fvq_clear_error()` clears it.
- Independent simulations share no global state and may run on separate threads; one simulation (or
  trace) must be used from one thread at a time. `fvq_sim_step` and `fvq_sim_advance` make no
  callbacks, so a binding may release its interpreter lock around them.

| Error code | Meaning |
| --- | --- |
| `FVQ_OK` | Success. |
| `FVQ_ERR_NULL_ARGUMENT` | A required pointer argument was NULL. |
| `FVQ_ERR_INVALID_ARGUMENT` | An argument was out of range or inconsistent. |
| `FVQ_ERR_MESH` | Mesh construction or validation failed. |
| `FVQ_ERR_SIGMA` | The vertical layering specification is invalid. |
| `FVQ_ERR_LIFECYCLE` | A call was made out of order (for example stepping before initializing). |
| `FVQ_ERR_DRY_COLUMN` | A column is dry; the three-dimensional mode requires every column wet. |
| `FVQ_ERR_SPECIES` | Species registration failed (duplicate or empty ID). |
| `FVQ_ERR_FILE` | A file could not be read or written. |
| `FVQ_ERR_UNSUPPORTED` | The library was built without a feature the call needs (for example NetCDF). |
| `FVQ_ERR_ALLOCATION` | Out of memory. |
| `FVQ_ERR_INTERNAL` | An unexpected failure; report it. |

### 5.3.2 The lifecycle of a simulation

```text
fvq_mesh_create / fvq_mesh_read_ugrid / fvq_mesh_read_package / fvq_mesh_create_channel
fvq_sigma_default (+ edits), fvq_options_default (+ edits)
fvq_sim_create(mesh, sigma, options)            -> FVQ_Simulation (the mesh is copied)
  fvq_sim_add_temperature / fvq_sim_add_species / fvq_sim_add_age   (before initialize)
  fvq_sim_set_initial_surface, fvq_sim_configure_json              (before initialize)
fvq_sim_initialize                               -> state allocated, solver prepared
  fvq_sim_step(dt) / fvq_sim_advance(duration) / fvq_sim_apply_inflow_frame(...)
  diagnostics, budgets, snapshots, checkpoints, derivative traces
fvq_sim_destroy, fvq_mesh_destroy
```

Species are registered between create and initialize because the state store is laid out
species-major over cells and is allocated once; that keeps the arrays at stable addresses, which
the Python bindings rely on for zero-copy views.

### 5.3.3 Functions

**Engine, errors and version** (`fvqual_engine.h`)

| Function | Purpose |
| --- | --- |
| `fvq_error_message` | Static description of an error code; never NULL, never freed. |
| `fvq_last_error`, `fvq_clear_error` | The detailed message of the calling thread's most recent failure; clear it. |
| `fvq_version`, `fvq_version_numbers` | Version string (for example `0.1.0-alpha.1`) and numeric components. |

**Meshes** (`fvqual_mesh.h`). A mesh is built once, queried freely and handed to simulations,
which copy it, so it may be destroyed right after `fvq_sim_create`.

| Function | Purpose |
| --- | --- |
| `fvq_mesh_create` | Builds a mesh from node coordinates and CSR face connectivity (mixed triangles and quadrilaterals). |
| `fvq_mesh_create_channel` | Builds a straight rectangular channel of quadrilateral cells (tests and examples). |
| `fvq_mesh_read_ugrid` | Reads a UGRID-1.0 two-dimensional mesh from a NetCDF-4 file (`FVQ_ERR_UNSUPPORTED` without NetCDF). |
| `fvq_mesh_read_package` | Reads a versioned SI mesh package with declared bed elevations (@ref fvq_meshpackage "Section 2.3"). |
| `fvq_mesh_destroy` | Releases a mesh. |
| `fvq_mesh_total_area`, `fvq_mesh_minimum_spacing` | Plan-view area (m²); shortest distance between adjacent face centroids (m), the length scale of the horizontal Courant limit. |
| `fvq_mesh_face_geometry` | Copies per-face geometry (centroids, areas, bed) into caller buffers. |
| `fvq_mesh_set_bed` | Overwrites the bed elevation of every face (m, positive up). |

**Vertical layering** (`fvqual_sigma.h`) and **options** (`fvqual_options.h`) are plain value
structs: `fvq_sigma_default` fills a specification with 10 uniform layers and a 0.05 m minimum
layer thickness, `fvq_sigma_validate` checks one without building anything, and
`fvq_options_default` fills the options with the defaults in Section 5.3.4.

**Simulations** (`fvqual_sim.h`)

| Function | Purpose |
| --- | --- |
| `fvq_sim_create`, `fvq_sim_destroy` | Create a simulation over a copy of a mesh with a sigma specification and options (NULL for defaults); release it. |
| `fvq_sim_add_temperature`, `fvq_sim_add_species`, `fvq_sim_add_age` | Register the reserved temperature species (°C), a transported species (ID, units, initial value) or the reserved water-age species (days); before initialize. |
| `fvq_sim_set_initial_surface` | Initial water-surface elevation per column (m); before initialize. |
| `fvq_sim_initialize` | Allocates state and prepares the solver. |
| `fvq_sim_stable_time_step` | Largest stable internal step for the current state (s). |
| `fvq_sim_step` | Advances exactly `dt` seconds, subcycling the external (barotropic) mode within. |
| `fvq_sim_advance` | Advances `duration` seconds, substepping at the Courant limit and landing exactly on the target time. |
| `fvq_sim_time` | Elapsed simulated time (s). |
| `fvq_sim_column_count`, `fvq_sim_layer_count`, `fvq_sim_cell_count`, `fvq_sim_species_count` | Sizes of the state arrays. |
| `fvq_sim_diagnostics` | Copies the diagnostics of the last advance into an `FVQ_Diagnostics` record: the last internal step (s), the largest horizontal velocity (m/s) and vertical interface flux (m/s), the surface-flux residual, the domain volume (m³), the largest gradient Richardson number, and the external substeps and internal steps taken. |
| `fvq_sim_total_volume`, `fvq_sim_species_mass` | Total water volume (m³); volume-weighted mass of a species (concentration × m³). |
| `fvq_sim_scalar_snapshot` | Copies one species' cell values, cell volumes and layer interfaces into caller buffers. |

**Configuration and budgets** (`fvqual_configuration.h`)

| Function | Purpose |
| --- | --- |
| `fvq_sim_configure_json` | Before initialize: one JSON object with the operations sections (`meteorology`, `sources`, `structures`, `outlet_groups`, `open_boundaries`, `internal_transfers`), in the same form as the composition arguments of @ref fvq_engine_ch2_operations "Section 2.5". Once a call has registered a `reaction_deck`, a later call is refused (`reaction species already registered; configure the reaction deck once`), so pass the deck and the operations in one call. |
| `fvq_sim_budget_value` | A named cumulative process amount, inventory or conservation residual (the `budget_*` names of Section 5.2.4). |

**Coupled inflows and checkpoints** (`fvqual_coupling.h`)

| Function | Purpose |
| --- | --- |
| `fvq_sim_apply_inflow_frame` | Applies one transfer frame (an ID, the interval `[start, end]`, and per-column water, heat relative to 0 °C and species masses with a placement: uniform, surface, bed, elevation or density-matched) and advances to `end`. A repeated ID with identical contents returns the earlier receipt without advancing; changed contents or negative water are refused; a failed interval rolls back. The donor (for example SWMM) has already debited the amounts. |
| `fvq_sim_transfer_species_receipt` | Mass of a named species accepted in a transfer (kg). |
| `fvq_sim_save_state`, `fvq_sim_restore_state`, `fvq_sim_release_state` | In-memory checkpoints of one initialized simulation, including its receipt ledger; restorable repeatedly until released. Restore keeps state buffers at their addresses but invalidates geometry views. Not restart files. |

**Derivative traces** (`fvqual_differentiation.h`, `fvqual_reactive.h`, `fvqual_column.h`). Each
family records a bounded trajectory (1 to 10,000 steps) of the actual solver and then evaluates it,
or its tangent (JVP) and adjoint (VJP) products, about the recorded baseline. What each holds fixed
is in Section 5.6.

| Functions | Purpose |
| --- | --- |
| `fvq_kernel_value`, `fvq_kernel_jvp`, `fvq_kernel_vjp` | Closed-form reference kernels (`FVQ_KERNEL_DECAY`, `FVQ_KERNEL_COLUMN_HEAT`, `FVQ_KERNEL_MIX`) for checking derivative machinery. |
| `fvq_sim_begin_scalar_trace`, `fvq_sim_end_scalar_trace`, `fvq_sim_capture_scalar_trace` | Record a passive-scalar trace of one species during stepping; capture it as an owned immutable snapshot that outlives the simulation. |
| `fvq_scalar_trace_size`, `fvq_scalar_trace_baseline`, `fvq_scalar_trace_source_id`, `fvq_scalar_trace_evaluate`, `fvq_scalar_trace_jvp`, `fvq_scalar_trace_vjp`, `fvq_scalar_trace_destroy` | Sizes; baseline states `[steps+1, cells]`, sources and times; source IDs; re-evaluation and derivative products with respect to initial values and source concentrations; release. |
| `fvq_sim_begin_reactive_trace`, `fvq_sim_end_reactive_trace`, `fvq_sim_capture_reactive_trace` | Record a multispecies reactive trace (transport plus reactions) during stepping and capture it. |
| `fvq_reactive_trace_size`, `fvq_reactive_trace_metadata`, `fvq_reactive_trace_baseline`, `fvq_reactive_trace_evaluate`, `fvq_reactive_trace_jvp`, `fvq_reactive_trace_vjp`, `fvq_reactive_trace_destroy` | Sizes and JSON metadata (parameter names and order); baseline states `[steps+1, species, cells]`; re-evaluation and derivative products with respect to initial concentrations and kinetic constants; release. |
| `fvq_sim_set_reaction_constant`, `fvq_sim_species_id` | Change a compiled kinetic constant (begin a new trace afterwards); a species' ID. |
| `fvq_column_create`, `fvq_column_size`, `fvq_column_metadata`, `fvq_column_baseline`, `fvq_column_evaluate`, `fvq_column_jvp`, `fvq_column_vjp`, `fvq_column_destroy` | Controlled thermal-column experiments configured by JSON (`layers`, `depth_m`, `surface_area_m2`, `bed_area_fraction`, `dt_s`, `duration_s`, `checkpoint_stride`, `initial`, `parameters`, `weather_constants`; unknown settings are refused): baseline, evaluation and derivative products of temperature and shear profiles. |

### 5.3.4 Simulation options

`FVQ_Options` holds the physical and numerical settings of a simulation
(`include/fvqual/capi/fvqual_options.h`); `fvq_options_default` fills it from the engine's
`InternalModeOptions` (`include/fvqual/hydro/internalmode.h`).

| Field | Meaning | Units | Default |
| --- | --- | --- | --- |
| `gravity` | Gravitational acceleration | m/s² | 9.80665 |
| `referenceDensity` | Boussinesq reference density | kg/m³ | 1000 |
| `coriolis` | Coriolis parameter (zero for small basins) | 1/s | 0 |
| `neutralViscosity` | Vertical eddy viscosity in neutral stratification | m²/s | 1.0 × 10⁻² |
| `backgroundViscosity` | Background vertical viscosity | m²/s | 1.0 × 10⁻⁶ |
| `backgroundDiffusivity` | Background vertical diffusivity; keep small or the thermocline erodes | m²/s | 1.0 × 10⁻⁷ |
| `convectiveMixing` | Vertical diffusivity applied where the column is statically unstable | m²/s | 0.1 |
| `horizontalViscosity` | Constant horizontal eddy viscosity | m²/s | 0 |
| `horizontalDiffusivity` | Constant horizontal eddy diffusivity | m²/s | 0 |
| `advectionScheme` | `FVQ_ADVECTION_UPWIND` (first order, bounded) or `FVQ_ADVECTION_MUSCL_FCT` (MUSCL with Zalesak flux correction) | — | `FVQ_ADVECTION_MUSCL_FCT` |
| `windStressX`, `windStressY` | Uniform surface wind stress | Pa | 0 |
| `surfaceHeatFlux` | Uniform prescribed surface heat flux, positive warming | W/m² | 0 |
| `heatCapacity` | Specific heat of water | J/(kg·K) | 4186 |
| `manningN` | Bed roughness | s/m^(1/3) | 0.03 |
| `cflNumber` | Courant number for the internal step, in (0, 1] | — | 0.5 |
| `minTimeStep`, `maxTimeStep` | Bounds on the internal step | s | 1.0 × 10⁻³, 300 |

The equations these settings enter are in the
@ref fvq_hydrodynamics_reference_manual "Hydrodynamics Reference Manual".

## 5.4 Python Bindings {#fvq_engine_ch5_python}

The `fvqual` package (`python/fvqual/`) wraps the C ABI with `ctypes`; the solver never calls back
into Python. `Library()` loads the core library from the `FVQUAL_LIBRARY` environment variable, or
else from `build/src/libfvqual-core.dylib`, `build/src/libfvqual-core.so` or
`build/bin/fvqual-core.dll` under the repository root, and raises `FileNotFoundError` when none
exists. Put the repository's `python` directory on `PYTHONPATH`.

| Module | Purpose |
| --- | --- |
| `fvqual` (`__init__.py`) | The public names: `Library`, `Mesh`, `Simulation`, `ScalarTrace`, `ThermalColumn`, `SigmaDepthObservation` and `ReactiveTrace`; the other modules are imported by name. |
| `engine` | Owned handles (`Library`, `Mesh`, `Simulation`) and conservative interval transfers; SI units throughout. |
| `recorded` | Reproducible runs with integrated donor exports, receipts and closed budgets. |
| `swmm` | One-way SWMM surface-boundary exports through accepted cumulative receipts. |
| `coupled` | A verified live SWMM surface boundary feeding a mixed-mesh FVQual reservoir. |
| `thermal` | Controlled thermal-column experiments using the native solver (Section 5.3.3). |
| `reactive` | Native reactive-transport derivatives, conditional on prescribed hydraulics. |
| `uncertainty` | Independent-prior ensembles and whole-run finite-difference references. |
| `scalar_uncertainty`, `reactive_uncertainty`, `kernel_uncertainty` | Local uncertainty on passive-scalar and reactive traces and on the reference kernels, compared with Monte Carlo; observation-design diagnostics. No calibrated posterior. |

`Mesh` and `Simulation` are context managers that own their native handles and release them on
exit. This program builds a closed rectangular basin, runs it for a minute and checks water and a
conservative dye against hand-computed totals:

~~~python
from math import isclose
from fvqual import Library, Mesh, Simulation

lib = Library()
species = {"dye": {"units": "kg/m3", "initial": 0.002}}
with Mesh.channel(lib, columns=4, length=100, width=20, bed=-5) as mesh:
    with Simulation(mesh, layers=4, temperature=12, species=species) as sim:
        sim.advance(60)
        assert isclose(sim.volume, 10000.0, rel_tol=1e-10)
        assert isclose(sim.mass("dye"), 20.0, rel_tol=1e-10)
        print(sim.time, sim.volume, sim.mean_temperature)
~~~

```text
60.0 10000.0 12.000000000000002
```

The basin holds 100 × 20 × 5 = 10,000 m³ and 0.002 × 10,000 = 20 kg of dye; with no forcing both
stay constant. The C test `tests/capi/test_capi.c` checks the same lifecycle with explicit creation
and destruction. The [recorded SWMM example](../../../../examples/swmm_reservoir/README.md) shows
packet replay, finite differences and ensembles; keep seeds, forcing, the model version and failed
samples with such results.

## 5.5 Time, Exchange and Vertical Coordinates {#fvq_engine_ch5_coordinates}

Elapsed seconds define operations schedules and the standalone output clock. In a component
workflow, align the Julian-day epoch before connecting calendar-based inputs. A transfer frame
identifies the beginning and end of its elapsed interval, the destination column, the placement,
the water volume, the heat relative to 0 °C and the species masses. The receiver checks and applies
the interval atomically and keeps its receipt for the session; in-memory restore supports
deterministic replay. A coordinated, durable restart would also have to restore the donor's ledger,
the transfer ID and the scheduler's clock. See @ref FVQual::Coupling::IntervalTransferReceiver.

The layered UGRID writer uses a two-dimensional topology and a vertical dimension. The CF sigma
coordinate runs from 0 at the surface to −1 at the bed and its depth term is positive downward;
FVQual's internal normalized coordinate increases downward from 0 to +1. Recover physical elevation
from the stored surface, depth and sigma metadata before comparing with a probe at fixed depth. See
@ref FVQual::IO::LayeredUgridWriter for the writer.

## 5.6 Sensitivities: What a Derivative Holds Fixed {#fvq_engine_ch5_derivatives}

A tangent product (JVP) maps an input perturbation to a first-order change in outputs. An adjoint
product (VJP) maps an output weighting back to input sensitivities. Their dot-product identity
checks the two implementations against each other; comparison with independently perturbed native
runs is a separate check that both represent the actual forward calculation.

| Trace | Differentiates | Holds fixed | Refuses |
| --- | --- | --- | --- |
| Passive scalar (`fvq_*scalar_trace*`) | Native upwind advection and implicit vertical diffusion of one passive pollutant, with respect to initial values and source concentrations (including gross withdrawals) | Hydraulics, geometry, source placement, vertical diffusivity and the time schedule | Temperature, salinity and age; MUSCL; horizontal diffusion; reactions; settling; internal transfers; open boundaries |
| Reactive (`fvq_*reactive_trace*`) | Upwind and vertical-diffusion transport with multispecies reactions, with respect to initial concentrations and kinetic constants, through the adaptive kinetics controller | Hydraulic and thermal trajectories, geometry, diffusivity, source discharge, placement and composition | Density-changing rates, self-shading, settling, horizontal diffusion, internal transfers, open boundaries; switching or domain boundaries and unconverged solves |
| Thermal column (`fvq_column_*`) | Temperature and shear profiles of one closed, always-wet column with Richardson mixing, including density, heat, wind and shear feedback and depth/area scaling | — (a controlled experiment: upwind, zero Manning and Coriolis, no sources, kinetics or settling) | Branch and clamp boundaries of the mixing scheme |

None of these is a derivative of a general reservoir, of SWMM parameters or of a HydroCouple
composition. A preparation failure at an unsupported configuration or switching boundary must be
carried into the interpretation of any sensitivity. The component exposes the conditional species
derivatives through the HydroCouple `Differentiable` capability when
`conditional_species_derivatives` is set (@ref fvq_engine_ch2_arguments "Section 2.2"). See the
[reactive derivative review](../../../../verification/reactive_uncertainty_review.py) and
@ref fvq_status.
