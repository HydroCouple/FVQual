@page fvq_application_ch1_operating_rules Chapter 1: Force a Reservoir and Audit the Result

## Run the scheduled release

Prepare the mesh once as described in @ref fvq_geometry, then run the [operations composition](../../../../examples/reservoir_operations/composition.json).

~~~sh
build/apps/fvqual run examples/reservoir_operations/composition.json
~~~

The workflow ends after 120 s and writes 18 records at times 7, 14, …, 119 and 120 s. Each operations argument uses the wrapper shown below. The section name matches the argument ID. This excerpt prescribes one tributary. The complete example adds the remaining controls.

~~~json
"sources": {
  "schema": "fvqual.operations/1.0",
  "section": "sources",
  "value": [{
    "id": "tributary", "column": 0, "placement": "surface",
    "temperature_c": 18, "concentrations": {"tracer": 0.01},
    "discharge_m3_s": 0.01,
    "schedule": [
      {"time_s": 0, "discharge_m3_s": 0.01},
      {"time_s": 33.5, "discharge_m3_s": 0.02}
    ]
  }]
}
~~~

| Section | What the example specifies | What to check on your site |
|---|---|---|
| `meteorology` | Air and dew-point temperatures in °C, wind in m/s, shortwave in W/m² and cloud fraction | Wind direction is toward the given angle, counterclockwise from +x, in radians. Set the measurement heights. Choose a single source of air-temperature forcing |
| `sources` | A positive tributary rate in m³/s placed in column 0 | Positive rates supply water and specified constituents. Negative rates withdraw ambient water and its constituents. Select the layer placement appropriate to the intake or inflow |
| `structures` | Pump capacity −0.002 m³/s in column 2 | Capacity sets the available withdrawal. The port's assigned group sets its requested release |
| `outlet_groups` | Positive demand increases at 40.5 s | Reference existing port IDs. Check the realized structure-out volume against demand and available capacity |
| `open_boundaries` | Inward 0.0001 m²/s along exterior edge [0,1] | Multiply specific discharge by edge length for m³/s. Stage, transmissive and wall conditions are also available. Declare scalar values for incoming water |
| `internal_transfers` | Move 0.001 m³/s from column 0 to 2 | Verify equal gross in and out. The transfer can redistribute heat or species even with zero net global volume |
| `reaction_deck` | Dissolved decay and particles settling to sediment | Use one inline deck or one `kinetics_file`. Match names and water/bed units to the species registry |

Schedules start at elapsed second zero and increase strictly. Each value holds until the next knot. The solver splits the integration at the knot, including a knot between output times. Weather records inherit omitted weather fields. Provide a complete series for each other scheduled control. In a sensitivity run, leave the output interval fixed while changing the integration ceiling so differences can be compared at the same physical times.

## Close the water budget by hand

The tributary contributes 0.01 × 33.5 + 0.02 × 86.5 = **2.065 m³**. The pump removes 0.0005 × 40.5 + 0.001 × 79.5 = **0.09975 m³**. Edge [0,1] is 10 m long and adds 0.0001 × 10 × 120 = **0.120 m³**. The internal transfer moves 0.120 m³ between columns. The predicted final storage is **1,002.08525 m³**.

@image html fvq_operations.svg "Recorded storage change and independently integrated controls. The markers show the output clock. The two schedule changes occur between records." width=760px

Open `examples/reservoir_operations/output/fields.csv`. Read the rows with `item=water_volume`, `index=0` and the final time. Compare them with `budget_water_source_in`, `budget_water_structure_out`, `budget_water_boundary_in` and `budget_water_residual`. An absolute residual near roundoff here tests the accounting. A wrong source assigned to a neighboring column can still close the global budget.

## Read spatial results and diagnose discrepancies

The CSV columns are `time,item,index,value`. A scalar inventory has one index per time, stage and depth have one value per face, and temperature has one per layered cell. Filter a single time before reconstructing a profile. For this case, rows with `item=temperature` and indices 0, 1 and 2 give column 0 from surface to bed. The final surface value is about 21.901 °C. Retain the manifest, composition, forcing and original mesh package with the CSV so the index and time axes can be reconstructed.

| Symptom | First check |
|---|---|
| A plausible hydrograph but the water balance is off by a factor of edge length | Compare boundary m²/s with tributary m³/s and confirm the edge endpoints |
| A profile appears inverted or unexpectedly mixed | Confirm layer zero is surface, inspect the physical interface elevations and check the initialized top-to-bottom profile |
| Water closes but heat or solute does not | Compare the signed heat-process terms, inlet concentration units, and actual withdrawal concentration. Recognized mass units convert to kg. Keep the declared concentration × volume or × bed-area basis for other units |
| Particles disappear from the water column | Compare `budget_particles_settling` with `budget_sediment_settling` of the areal receiver. This example transfers about 0.0480 kg to the bed |
| Output stops early | Check terminal output and the component's final status in the manifest. Check data paths, strictly increasing schedule times, wet geometry, valid exterior edges and known species names |

The CLI uses a CSV writer for time-stepped compositions. Applications using the IO library can write layered UGRID NetCDF through @ref FVQual::IO::LayeredUgridWriter.
