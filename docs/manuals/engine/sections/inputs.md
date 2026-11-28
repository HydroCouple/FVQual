@page fvq_inputs Composition and argument reference

The runnable examples use composition schema `1.1`. The top level groups a component instance and its arguments, a `time_stepped` workflow, a list of writers, and the path for the run manifest. A component instance ID identifies this receiver within the workflow. Its component information ID is `fvqual.component`. Use the [complete minimal basin](../../../../tests/compositions/standalone_basin.json) or [reactive case](../../../../examples/reactive_transport/composition.json) as a starting document. For a complete imported mesh with a prescribed exterior-edge inflow, use @ref fvq_meshcase.

## Domain and clock

| Argument | Shape, default and interpretation |
|---|---|
| `geometry_counts` | Two integers, generated horizontal columns and layers. Default [10, 10]. A supplied mesh determines the horizontal count |
| `geometry_values` | Six entries in order: length, width, depth (m), temperature (°C), coupling interval and duration (s). Defaults [1000, 200, 20, 10, 3600, 86400] |
| `mesh` | Optional mesh argument. The portable example supplies an object with `@uri` pointing to the package manifest. Keep its referenced NetCDF companion accessible |
| `layer_count`, `sigma_interfaces` | Named integer override and optional array of normalized interfaces. Explicit values increase from 0 to 1, including both endpoints. If both are supplied their counts must agree |
| `initial_surface_elevation_m` | One value or one per horizontal face, in the bed's vertical datum. By default bed plus package initial depth when available, otherwise 0 m |
| `initial_temperature_c` | One value, one per layer, or one per cell in face-major order. Defaults to the geometry temperature |
| `initial_velocity_x_m_s`, `initial_velocity_y_m_s` | Each accepts one value or one per cell. Default zero |
| `epoch_julian_day` | UTC epoch expressed as Julian day. Default 2440587.5 for synthetic cases. Align calendar data and the donor explicitly in a real event |
| `duration_s`, `coupling_interval_s` | Named scalar overrides for the last two geometry entries. The last workflow interval can be shorter |
| `maximum_time_step_s`, `horizontal_diffusivity_m2_s` | Internal-step ceiling in seconds (default 300) and nonnegative horizontal scalar diffusivity in m²/s (default zero) |

Named numeric array arguments use a `values` array, for example `"layer_count":{"values":[3]}`. In a three-layer case, `"sigma_interfaces":{"values":[0,0.15,0.55,1]}` puts 15%, 40% and 45% of the depth in successive layers. At 5 m depth these thicknesses are 0.75, 2.00 and 2.25 m. A surface thermistor then samples a different physical interval from the one in a uniform three-layer configuration. See @ref fvq_geometry and @ref fvq_storage.

## Constituents, forcing and execution

| Argument or input | How to use it |
|---|---|
| `conservative_species` | Map species IDs to initial concentrations in kg/m³. Match case and spelling in all loads |
| `kinetics_file`, `reaction_deck` | Choose a text deck by URI or an inline operations section. The deck can declare additional species, constants, rates, settling and optics |
| `reaction_constants` | Map existing constant names to finite override values in deck units |
| `conditional_species_derivatives` | Integer flag, default 0. A value of 1 selects the restricted upwind species sensitivity workflow described in @ref fvq_interfaces |
| `met_air_temperature`, `air_temperature` | Legacy whole-series argument (times in model days) and live air-temperature input. The operations weather deck has its own elapsed-seconds schedule. Choose a compatible forcing pathway |
| `meteorology`, `sources`, `structures`, `outlet_groups`, `open_boundaries`, `internal_transfers` | Structured operational arguments, with the wrapper and schedules in @ref fvq_forcinginput |
| `recorded_inflows`, `integrated_inflows` | Recorded interval file or live transfer input. Choose a single owner for coupled delivery. See @ref fvq_exchange |

Set `writers` to a CSV writer and set `run.manifest` to a path beside the case results. Keep each scenario in its own folder with its original relative input layout. The modeler's filesystem path is resolved relative to the composition for these examples. The implementation checks the actual mesh size and species registry during initialization. [Component argument definitions and validation](../../../../src/component/fvqualcomponent.cpp)
