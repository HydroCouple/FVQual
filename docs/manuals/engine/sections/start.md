@page fvq_start First run and reaction inputs

## Build the command-line runner

Use a C++20 compiler, CMake 3.21 or newer, and HydroCoupleSDK 2.0 with its tools library. The platform presets use vcpkg and enable NetCDF. Set `VCPKG_ROOT` to your vcpkg checkout. The following commands assume the SDK is installed and its dependencies are visible to CMake. Replace the preset with `linux` or `windows` on those platforms. Multi-configuration generators may place the executable under a configuration subdirectory.

~~~sh
cmake --preset macos -DCMAKE_PREFIX_PATH=/path/to/sdk-install
cmake --build build --target fvqual --parallel
build/apps/fvqual version
build/apps/fvqual run examples/reactive_transport/composition.json
~~~

For an SDK source build, pass `-DFVQual_SDK_SOURCE_DIR=/path/to/HydroCoupleSDK` and supply the matching HydroCouple headers as required by the SDK. The `no-deps` preset disables NetCDF and supports the generated rectangular basin in this first run. The imported mesh in @ref fvq_geometry requires a NetCDF-enabled build. See the [build presets](../../../../CMakePresets.json).

## Read the composition

The [reactive composition](../../../../examples/reactive_transport/composition.json) selects component ID `fvqual.component`. Its arguments supply a generated basin and a text reaction deck. Paths in `@uri`, the CSV writer and the run manifest resolve relative to the composition directory. Copy the entire example directory before experimenting if you want to preserve a previous run.

| Argument | Value in this case | Meaning |
|---|---|---|
| `geometry_counts` | `[2, 3]` | Two horizontal columns, three layers per column |
| `geometry_values` | `[20, 10, 5, 12, 1080, 21600]` | Length, width and depth in metres, initial °C, coupling interval and duration in seconds |
| `maximum_time_step_s` | 300 | Ceiling for an internal step. The workflow records results every 1,080 s here |
| `kinetics_file` | `reaction.rxn` | Species, initial concentrations, constants and rate laws |
| `conditional_species_derivatives` | 1 | Selects the supported upwind path for this sensitivity example |
| `sources` | 0.001 m³/s into column 0 | Surface inflow at 12 °C carrying 0.001 kg/m³ of A |

The [reaction deck](../../../../examples/reactive_transport/reaction.rxn) defines the water-column rate of conversion as `k*A*(1+B/cref)`. The A law subtracts this rate and the B law adds it. Each species starts in kg/m³. The factor in parentheses is dimensionless and `k` is per second. Changing the unit string alone cannot convert a rate law. For a parameter experiment, edit the composition's `reaction_constants.k` override, rerun in a separate case folder and compare both inventories at the same time.

## Check the six-hour inventory

The run writes `output/fields.csv` and `output/run.json` beside the composition. The first recorded time is 1,080 s and the twentieth is 21,600 s. The basin initially contains 1,000 m³ and 0.2500 kg of A+B. The inlet adds 21.6 m³ carrying 0.0216 kg of A. At six hours, expect about **0.141988 kg of A** and **0.129612 kg of B**. Their sum equals 0.271600 kg. A change in the sum beyond the inlet contribution warrants checking the source and reaction ledgers separately.

@image html fvq_reaction.svg "Whole-basin inventories from the reactive example. The dashed line independently accounts for the initial mass and inlet load." width=720px

Read `inventory_A` and `inventory_B` for total mass. The items `A` and `B` hold individual cell concentrations. Summing those concentrations would give disproportionate weight to small cells. See @ref fvq_transport for the cell-volume weighting.
