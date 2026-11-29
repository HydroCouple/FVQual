@page fvq_engine_ch4_reports CHAPTER 4 - Reports, Budgets and Output Items

@tableofcontents

## 4.1 Output Items

Every FVQual component publishes the outputs below. `fvqual run` records all numeric ones after every
coupling interval in the results CSV (@ref fvq_engine_ch3_csv) and describes each in the run manifest
(@ref fvq_engine_ch4_manifest). A host that couples FVQual reads the same items as exchange outputs.
They are created in `FVQualComponent::createOutputs` and filled in `FVQualComponent::publishTemperature`
([src/component/fvqualcomponent.cpp](../../../../src/component/fvqualcomponent.cpp)).

### 4.1.1 Output dictionary {#fvq_engine_ch4_items}

| Item | Dimensions | Units | Value kind | Meaning |
|---|---|---|---|---|
| `temperature` | faces × layers | °C | intensive | Cell temperature. |
| `eta` | columns | m | intensive | Free-surface elevation of each column, in the mesh datum. |
| `water_depth` | columns | m | intensive | Water depth of each column (surface less bed). |
| `velocity_x`, `velocity_y` | faces × layers | m/s | intensive | Cell velocity along the mesh x and y axes. Where a steady surface slope is held (a wind setup, for example), the depth mean includes a numerical current of the first-order external scheme (Hydrodynamics Reference §4.12); the transport does not. |
| `cell_volume` | faces × layers | m³ | extensive | Cell volume at the recorded time. |
| `<species id>` | faces × layers | the species' units | intensive | Every registered species other than temperature: reaction-deck, `conservative_species` and `recorded_inflows` species. A `BENTHIC` species holds its areal value in each column's bottom cell and 0 above it. A species with units other than the convertible ones (@ref fvq_engine_ch4_budgets) is labeled `<id> (<units>; dimensions undeclared)`. |
| `water_volume` | settings (1) | m³ | extensive | Total water volume. |
| `heat_inventory` | settings (1) | J | extensive | Heat relative to 0 °C. |
| `inventory_<id>` | settings (1) | kg | extensive | Total mass of a transported species declared in `kg/m3`, `mg/L`, `g/m3`, `ug/L` or `mg/m3`. |
| `accepted_water`, `accepted_heat` | settings (1) | m³, J | extensive | Totals accepted from recorded or live coupled inflows. |
| `accepted_<id>` | settings (1) | kg | extensive | Species mass accepted from coupled inflows, for the same species as `inventory_<id>`. |
| `budget_water_…`, `budget_heat_…`, `budget_<id>_…` | settings (1) | m³, J, kg (or declared basis) | extensive | Cumulative process budgets (4.2). |
| `accepted_transfer_id` | settings (1) | text | | ID of the last accepted coupled transfer. A string: not written to CSV. |

Remarks:
- Dimension names are those the manifest records: `faces` and `layers` for layered items,
  `columns` for column items, `settings` for basin totals. Element order in the CSV is face-major
  (@ref fvq_engine_ch3_csv).
- Layered items also publish the elevations of their layer interfaces, recorded as the
  `__hc_interfaces_<hex>` rows of the CSV.
- Temperature is always registered (as `__TEMPERATURE__`), so the heat items always exist; with no
  weather and no sources the heat inventory stays constant.

## 4.2 Process Budgets {#fvq_engine_ch4_budgets}

A process budget is a cumulative ledger, kept by the solver from its initialization, of every way
water, heat and each species enter, leave or change, with a residual that measures how well the
state agrees with the ledger. The ledger is `ProcessBudget`
([include/fvqual/hydro/processbudget.h](../../../../include/fvqual/hydro/processbudget.h)); the
published names are made by `processBudgetValues`
([src/forcing/operationsconfiguration.cpp](../../../../src/forcing/operationsconfiguration.cpp)).

### 4.2.1 Budget items

For each family — `water`, `heat`, and every species ID — and each origin — `source`, `structure`,
`boundary`, `coupled`, `transfer` — the component publishes:

| Item | Meaning | Sign |
|---|---|---|
| `budget_<family>_initial` | Inventory when the solver was initialized. | as the inventory |
| `budget_<family>_<origin>_in` | Amount that has entered by that origin since the start. | positive magnitude |
| `budget_<family>_<origin>_out` | Amount that has left by that origin since the start. | positive magnitude |
| `budget_<family>_residual` | Current inventory less the ledger's expected inventory (below). | signed |
| `budget_heat_settling`, `budget_heat_reaction`, `budget_<id>_settling`, `budget_<id>_reaction` | Net change by settling and by reactions (heat and species only). | signed: negative removes from the water column |
| `budget_heat_shortwave` | Net shortwave absorbed, surface and penetrating. | positive heats |
| `budget_heat_longwave_in` | Atmospheric longwave absorbed. | positive |
| `budget_heat_back_radiation` | Longwave emitted by the water. | negative |
| `budget_heat_latent` | Evaporative heat exchange. | signed, normally negative |
| `budget_heat_sensible` | Conductive exchange with the air. | signed |
| `budget_heat_prescribed` | A prescribed surface heat flux, set only through the C++ API (`InternalModeOptions::surfaceHeatFlux`). | signed; 0 in a composition run |

Origins: `source` is the `sources` section; `structure` is `structures` (and the ports of outlet
groups), with positive-capacity pumps as the only `_in`; `boundary` is open boundaries; `coupled` is
recorded and live integrated inflows; `transfer` is internal transfers, whose `_in` and `_out` are
always equal. Water budgets are in m³.

### 4.2.2 Residuals

With \f$ V \f$ the current water volume, \f$ M_s \f$ the current inventory of family *s*, and sums
over the five origins *o*:

\f[ r_\mathrm{water} = V - \left( V_0 + \sum_o \left( V^\mathrm{in}_o - V^\mathrm{out}_o \right) \right) \f]

\f[ r_s = M_s - \left( M_{s,0} + S_s + R_s + \sum_o \left( M^\mathrm{in}_{s,o} - M^\mathrm{out}_{s,o} \right) + \delta_s\, Q_\mathrm{surface} \right) \f]

where \f$ S_s \f$ and \f$ R_s \f$ are the settling and reaction terms, \f$ Q_\mathrm{surface} \f$ is
the sum of the six surface heat terms, and \f$ \delta_s \f$ is 1 for heat and 0 for a species. Heat
amounts are in J, species amounts in kg (or the declared basis), water in m³. A residual near round-off means every exchange is accounted
for. A residual that grows means an exchange the ledger does not see — the first thing to check when a
result looks wrong.

### 4.2.3 Units and conversions

- **Heat.** Temperature inventories are converted with the reference density and heat capacity,
  \f$ \rho_0 c_p = 1000 \times 4186 \f$ J/(m³·K), to joules relative to 0 °C. The surface terms are
  accumulated in J directly. Latent heat is energy only: evaporation does not remove water.
- **Species.** Concentration × m³ inventories are converted to kg by the declared units: `kg/m3` and
  `kg/m2` by 1; `mg/L`, `g/m3` and `g/m2` by 10⁻³; `ug/L` and `mg/m3` by 10⁻⁶. A `BENTHIC` species'
  inventory is its areal value × the bed interface area of each column, the plan area on a prismatic
  column. For any other units string the
  budget stays in the declared basis — concentration × m³, or × m² for a benthic species — and its
  manifest description says so, for example `AGE inventory (d * m3)`.
- Every budget item is cumulative: subtract two records to get the amount over an interval.

Example:
The `ops-sources` example (@ref fvq_engine_ch2_sources) at 120 s:

```text
120,water_volume,0,120008.99999999999
120,budget_water_initial,0,120000
120,budget_water_residual,0,-1.4551915228366852e-11
120,budget_water_source_in,0,57.60000000000003
120,budget_water_source_out,0,48.599999999999994
120,heat_inventory,0,7032084574324.5195
120,budget_heat_initial,0,7032480000000
120,budget_heat_residual,0,-0.0058477744460105896
120,budget_heat_source_in,0,3039036000
120,budget_heat_source_out,0,3434461675.4748368
120,inventory_tracer,0,0.077999999113762222
120,budget_tracer_residual,0,-5.5511151231257827e-17
120,budget_tracer_source_in,0,0.078000000000000014
120,budget_tracer_source_out,0,8.8623773275611085e-10
```

The water closes: 120,000 + 57.6 − 48.6 = 120,009 m³. The heat closes to 0.006 J in 7 × 10¹² J:
7.03248 × 10¹² + 3.039036 × 10⁹ − 3.434462 × 10⁹ = 7.0320846 × 10¹² J. The initial heat is the
layer profile 20, 16, 12 and 8 °C over four 30,000 m³ layers, (56 °C × 30,000 m³) × 4.186 × 10⁶ J/(m³·K).
The tracer that left through the intake (8.9 × 10⁻¹⁰ kg) is what the selective withdrawal drew from
the near-zero tracer of the upper layers. Surface terms for a weather-driven run are shown in
@ref fvq_engine_ch2_meteorology; settling and reaction terms in @ref fvq_engine_ch2_deck_examples.

## 4.3 Constituent Inventories {#fvq_engine_ch4_inventories}

| Item | Definition |
|---|---|
| `water_volume` | \f$ \sum_i V_i \f$ over all cells (m³). |
| `heat_inventory` | \f$ \rho_0 c_p \sum_i T_i V_i \f$ (J relative to 0 °C). |
| `inventory_<id>` | \f$ f_u \sum_i C_i V_i \f$ (kg), with \f$ f_u \f$ the unit factor of 4.2.3. |

Remarks:
- Use these, not sums of cell concentrations, to compare masses: cells differ in volume, and a
  column's cells change volume as the surface moves.
- `inventory_<id>` exists only for transported species in convertible concentration units. A
  benthic store's inventory is read from its budget (`budget_<id>_initial` plus its terms, or the
  areal values × bed areas).
- Each inventory equals its `budget_<family>_initial` at the start; inventory less the ledger is
  the residual.

## 4.4 Coupling Receipts {#fvq_engine_ch4_receipts}

Recorded inflows (`recorded_inflows`) and live integrated inflows (`integrated_inflows`) deliver water,
heat and species in transfer frames: amounts already removed from a donor model over a stated
interval (@ref fvq_engine_ch2_inflows). The receiver
(`Coupling::IntervalTransferReceiver`, [src/coupling/intervaltransfer.cpp](../../../../src/coupling/intervaltransfer.cpp))
keeps one receipt per frame ID.

| Item | Meaning |
|---|---|
| `accepted_water` | Sum of accepted volumes over all receipts (m³). |
| `accepted_heat` | Sum of accepted heat (J relative to 0 °C). |
| `accepted_<id>` | Sum of accepted species mass (kg). |
| `accepted_transfer_id` | ID of the last accepted frame. |

Rules the receiver applies:
- A frame is accepted whole or not at all. Its interval must start at the receiver's current time
  and have positive length; the receiver then advances the whole interval with the frame's water
  entering as sources of origin `coupled`. If the advance fails, the model is restored to the start
  of the interval and the receipt is discarded.
- A frame ID already accepted with identical contents returns the stored receipt and changes
  nothing, so a replayed frame is not counted twice. The same ID with different contents is refused.
- Each inflow needs a valid column and nonnegative, finite amounts; heat needs positive water; every
  transported species of the receiver must be listed (zero allowed), and species transfers need
  `kg/m3` species.
- Accepted amounts equal requested amounts, so `accepted_*` equals the `budget_*_coupled_in` items.

Example:
The repository's [SWMM reservoir example](../../../../examples/swmm_reservoir/composition.json) replays
four one-second frames from
[inflow_series.json](../../../../examples/swmm_reservoir/inflow_series.json) (0.01, 0.02, 0.03 and
0.01 m³). Run in a copy of its folder, it records:

```text
1,accepted_water,0,0.01
1,accepted_heat,0,502320
1,accepted_tracer,0,0.002
1,budget_tracer_coupled_in,0,0.002
4,water_volume,0,1000.0699999999999
4,accepted_water,0,0.069999999999999993
4,accepted_heat,0,3516240
4,accepted_tracer,0,0.014
4,budget_tracer_coupled_in,0,0.014
4,inventory_tracer,0,0.014000000000000002
```

502,320 J per 0.01 m³ is 12 °C (502,320 / (0.01 × 4.186 × 10⁶)). The 0.014 kg of tracer accepted is
the basin's whole tracer inventory, which started at 0.

Messages:
`transfer ID reused with different contents`;
`transfer needs unique ID and interval starting at receiver time`;
`invalid inflow column, amount or heat convention`; `unsupported inflow placement`;
`water-associated heat requires positive water volume`; `receiver has no temperature species`;
`invalid species identity or mass`;
`species transfer requires a transported species, not temperature, age or a benthic store: '<id>'`;
`recorded and live inflows deliver kilograms, which cannot be converted to species '<id>' in '<units>'; declare it in kg/m3, g/m3, mg/L, mg/m3 or ug/L`;
`declare mass, including zero, for every incoming species`; `transfer totals overflow`; and a failed
interval's own message followed by `; interval rolled back`.

## 4.5 The Run Manifest {#fvq_engine_ch4_manifest}

`fvqual run` writes the run manifest after the writers have finished, only when the run completes
(`status` `completed`); a failed run leaves no manifest. The SDK's `RunRecorder` writes it
([runmanifest.cpp](https://github.com/HydroCouple/HydroCoupleSDK/blob/fd1ad071cb9c5b08e81b25291417c947204697ec/src/hydrocouplesdk/io/runmanifest.cpp)).

| Key | Contents |
|---|---|
| `schema_version` | `1.0`. |
| `run` | `id` (a UUID), `caption` (`fvqual run <version>`), `started` and `finished` (ISO-8601 UTC), `wall_seconds`, `status` (`completed`, `failed` or `stopped`; `fvqual run` writes only `completed`), and `host` when known. |
| `versions` | `sdk` and `interface` versions of HydroCoupleSDK. |
| `composition` | `path` (as given on the command line) and `embedded` (the composition as the SDK read it, with defaults filled in, such as the workflow `id`). A `sha256` of the document is written only when a host supplies one; `fvqual run` does not. |
| `components` | One object per component: `id`, `caption` (`FVQual`), `final_status` (`Finished`), `errors` when any. |
| `results` | One entry per recorded item (below), in the order the writer first saw them. |

Result entry keys:

| Key | Contents |
|---|---|
| `item`, `variable` | Output ID; for CSV both are the item ID. |
| `component` | ID of the component that owns the item. |
| `artifact`, `format` | File name relative to the manifest's folder, and `csv`. |
| `kind` | Element type, `Float64`. |
| `dimensions`, `shape` | `time` followed by the item's dimensions, and the sizes (number of records first). |
| `time` | `count`, `start`, `end` (s), `units` (`seconds_since_start`) and `epoch_julian_day`, the Julian day of time 0 (the component's `epoch_julian_day`, 2440587.5 = 1970-01-01 by default). |
| `units`, `quantity` | Unit caption, and its `scale` and `offset` to SI, its `powers` of the ten fundamental dimensions (length, mass, time, electric current, temperature, amount of substance, luminous intensity, currency, unitless, plane angle) and its `value_kind` (1 intensive, 2 extensive). |
| `description` | The item's caption, when it has one. |
| `mesh` | Mesh variable name, for writers that store one (not the CSV writer). |
| `location`, `geometry` | For spatial items: `face`, and the recorded geometry `artifact` (@ref fvq_engine_ch3_geometry), the `entity_axis` (position of the face dimension in `dimensions`), and for layered items `layer_axis`, `vertical_kind` (1 = sigma) and `vertical`, a result entry for the interface elevations. |

Example (from the three-face case; the `composition.embedded` block is shortened):

```text
{
  "components": [{"caption": "FVQual", "final_status": "Finished", "id": "reservoir"}],
  "composition": {"embedded": {...}, "path": "case.json"},
  "run": {
    "caption": "fvqual run 0.1.0-alpha.1",
    "finished": "2026-11-28T04:27:18Z",
    "id": "1597a18e-28f0-4b9b-8053-2975bb52a67f",
    "started": "2026-11-28T04:27:18Z",
    "status": "completed",
    "wall_seconds": 0.003562375
  },
  "schema_version": "1.0",
  "versions": {"interface": "2.0.0-beta.1", "sdk": "2.0.0-beta.1"},
  "results": [
    {
      "artifact": "fields.csv",
      "component": "reservoir",
      "dimensions": ["time", "faces", "layers"],
      "format": "csv",
      "geometry": {
        "artifact": "geometry_e168f5d5-ed9d-4afc-bd43-e17bd2e12daf_0.json",
        "entity_axis": 1,
        "layer_axis": 2,
        "vertical": {
          "artifact": "fields.csv",
          "dimensions": ["time", "dim0", "dim1"],
          "format": "csv",
          "item": "__hc_interfaces_7265736572766f69722f74656d7065726174757265",
          "kind": "Float64",
          "shape": [4, 3, 4],
          "time": {"count": 4, "end": 4.0, "start": 1.0, "units": "seconds_since_start"},
          "variable": "__hc_interfaces_7265736572766f69722f74656d7065726174757265"
        },
        "vertical_kind": 1
      },
      "item": "tracer",
      "kind": "Float64",
      "location": "face",
      "quantity": {"offset": 0.0, "powers": [-3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                   "scale": 1.0, "value_kind": 1},
      "shape": [4, 3, 3],
      "time": {"count": 4, "end": 4.0, "epoch_julian_day": 2440587.5, "start": 1.0,
               "units": "seconds_since_start"},
      "units": "kg/m3",
      "variable": "tracer"
    },
    {
      "artifact": "fields.csv",
      "component": "reservoir",
      "dimensions": ["time", "settings"],
      "format": "csv",
      "item": "budget_water_boundary_in",
      "kind": "Float64",
      "quantity": {"offset": 0.0, "powers": [3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                   "scale": 1.0, "value_kind": 2},
      "shape": [4, 1],
      "time": {"count": 4, "end": 4.0, "epoch_julian_day": 2440587.5, "start": 1.0,
               "units": "seconds_since_start"},
      "units": "m3",
      "variable": "budget_water_boundary_in"
    }
  ]
}
```

The `tracer` entry is 4 records × 3 faces × 3 layers of kg/m³ (powers: length −3, mass 1); its
interfaces are 4 × 3 faces × 4 interfaces. The budget entry is one m³ value per record.

## 4.6 What Each Writer Records {#fvq_engine_ch4_writers}

| Writer | Items | When |
|---|---|---|
| Results CSV (`fvqual run`) | Every numeric output of 4.1.1, plus the interface elevations of the layered items | After every coupling interval |
| Run manifest (`fvqual run`) | A description of every recorded item, the composition, components and run status | Once, after a completed run |
| Recorded geometry (`fvqual run`) | Node coordinates, connectivity and references of each mesh | Once |
| Layered UGRID NetCDF (library) | The layered and column fields a host registers | Every snapshot the host sends |
| Mesh qualification report (`inspect-mesh`) | Topology, quality and reference fields (@ref fvq_engine_ch2_inspect_mesh) | On request |
| `fvqual-degray` CSVs | Daily dam and basin series, profiles, the 3D temperature field, budgets and audits (@ref fvq_engine_ch3_degray_outputs) | At the start, every day and at the end |
