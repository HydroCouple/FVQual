@page fvq_decks Input records for weather, chemistry, replay and legacy W2 cases

Choose the reader that matches both the file structure and the physical quantity. An operational discharge is a rate per second. A recorded transfer is an amount integrated over an interval. A W2 time series uses model days. An input can have the right number of columns and still apply the wrong total load if those conventions are mixed.

## Spatial and time-varying weather in composition JSON

This is the complete value of the `meteorology` argument for a three-face mesh. Put it under `components[0].arguments.meteorology`. Face order is the order of `face_ids` in the mesh package.

~~~json
{
  "schema": "fvqual.operations/1.0",
  "section": "meteorology",
  "value": {
    "values": {
      "air_temperature_c": 19, "dew_point_c": 12,
      "wind_speed_m_s": [1, 2, 3], "wind_towards_rad": 0,
      "shortwave_w_m2": 100, "cloud_fraction": 0.2,
      "pressure_pa": 101325, "albedo": 0.08
    },
    "records": [
      {"time_s": 0, "shortwave_w_m2": 100},
      {"time_s": 2.5, "shortwave_w_m2": 200}
    ]
  }
}
~~~

All three faces receive 19 °C air. Only the quad receives 3 m/s wind. A scalar broadcasts to all faces. An array must have exactly one entry per face. A one-element JSON array therefore fails on this three-face mesh. The first record starts at zero, times strictly increase in elapsed seconds, and each weather change retains the preceding values of omitted fields. A switch can occur inside a reporting interval. Wind and shortwave must be nonnegative, pressure positive, and cloud and albedo between zero and one. `wind_towards_rad` is a vector direction measured from the positive x axis toward positive y. Convert meteorological wind-from bearings before entry. [Weather reader and schedule validation](../../../../src/forcing/operationsconfiguration.cpp)

## Reaction deck grammar

Use `"kinetics_file":{"@uri":"reaction.rxn"}` in the arguments, or provide equivalent text through the inline `reaction_deck` wrapper. Separate fields with whitespace. Section names and scopes accept upper or lower case. A semicolon starts a comment. Use the same species and constant identifiers throughout. The following is a complete, closed two-species deck for water-column conversion.

~~~text
[SPECIES]
A kg/m3 0.002
B kg/m3 0
[CONSTANTS]
k 1/86400
[RATES]
A WATER -k*A
B WATER  k*A
~~~

Here k is one inverse day expressed in inverse seconds. In a closed, well-mixed column, A(t) = A(0) exp(−kt) and A+B stays at 0.002 kg/m³. These provide checks on both elapsed time and conservation when authoring a new deck.

| Section | One data row | Interpretation |
|---|---|---|
| `[SPECIES]` | `id units initial [BENTHIC]` | One initial value, given as a single numeric token or a variable-free expression. A benthic store has an areal basis. |
| `[CONSTANTS]` | `name value` | A variable-free expression such as `1/86400` must fit in one whitespace-delimited field. Parameters inherit the units required by the rate law. |
| `[RATES]` | `species scope expression` | Use WATER, SURFACE or BED. Spaces are allowed in the expression. WATER rates act per volume, surface and bed fluxes for water species act per area. See @ref fvq_reactions for benthic storage and area conversion. |
| `[SETTLING]` | `species speed [benthic_receiver]` | Downward speed in m/s. A receiver names the benthic store that collects settled material. |
| `[LIGHT]` | `species attenuation` | Adds species-dependent attenuation. Choose coefficient units so multiplication by the species concentration gives inverse metres. |

Read a file and line diagnostic against the original unwrapped deck. An undeclared identifier in a rate can also fail when the network is bound. The [parser](../../../../src/kinetics/reactionfile.cpp), [grammar tests](../../../../tests/test_reactionfile.cpp) and [shipped reaction file](../../../../examples/reactive_transport/reaction.rxn) provide working references.

## Recorded inflows

Use `"recorded_inflows":{"@uri":"inflow_series.json"}`. Below is a complete one-second file. For a closed-basin replay, use the SMS package in @ref fvq_meshtext or a generated basin. A SWMM package carrying an imported inlet still requires the explicit boundary mapping. Set the component coupling interval and duration to 1 s, and give it at least one wet column. The file declares its own tracer.

~~~json
{
  "schema": "fvqual.inflow-series/1.0",
  "units": {"time": "elapsed_s", "water": "m3",
            "heat": "J_relative_to_0_degC", "species": "kg"},
  "epoch_utc": "2026-01-01T00:00:00Z",
  "species": {"tracer": {"units": "kg/m3", "initial": 0}},
  "frames": [{
    "id": "inlet/0", "start_s": 0, "end_s": 1,
    "inflows": [{
      "column": 0, "placement": "surface",
      "volume_m3": 0.01, "heat_j": 502320,
      "species_mass_kg": {"tracer": 0.002}
    }]
  }]
}
~~~

The units object must match the four literals shown. The loader reads frame times in elapsed seconds; keep the calendar epoch consistent in the composition and donor metadata when correlating observations. Each frame needs a unique nonempty ID, a start equal to the previous end (first start zero), and a later finite end. Each inflow targets a nonnegative integer column, carries finite nonnegative water, and names any species masses in kg. Zero water permits zero associated heat and mass only. Placement defaults to uniform and can be `surface`, `bed`, `elevation` or `density-matched`. Supply `elevation_m` in the mesh datum for elevation placement.

The example delivers 0.002 kg in 0.01 m³. Its implied concentration is 0.2 kg/m³. Entering that concentration as `species_mass_kg` would overdeliver by a factor of 100. [Recorded inflow reader](../../../../src/component/recordedinflowargument.cpp) · [Four-frame example](../../../../examples/swmm_reservoir/inflow_series.json)

## CE-QUAL-W2 DeGray input directory

The dedicated `fvqual-degray` driver reads an input directory. These legacy records retain the W2 horizontal segment and vertical layer conventions. For the study geometry, datum assumptions, observations and seasonal settings see @ref fvq_field.

| File | Layout and driver use |
|---|---|
| `bth1.csv` | Comma-separated segment-index row, then named segment rows. `DLX` is segment length, `ELWS` water surface elevation, `PHI0` orientation and `FRIC` friction. After `LAYERH` each row gives positive layer thickness followed by a nonnegative width per segment and a trailing layer label. The reader uses row order. Zero-width padding at branch ends is excluded from active segments. |
| `vpr.npt` | Constituent header followed by profile values, which may span lines. The second header token is `T2I` or `C2I`. The driver selects the `TEMP` profile for initial conditions. |
| `met.npt` | Whitespace-separated time and weather columns with a header. DeGray uses air and dew-point temperature, wind speed, wind direction and cloud cover. Its driver converts cloud tenths to a fraction and computes incident solar radiation. |
| `qin_br1.npt`, `tin_br1.npt`, `qot_br1.npt` | First numeric column is model day; the next carries branch inflow rate, inflow temperature or outflow rate, respectively. The reader interpolates values linearly in time and clamps at the ends. |
| `wsc.npt` | Optional wind-speed multiplier per segment. A wrapped record can continue on subsequent numeric lines. The driver reads the expected segment count before applying the multiplier. |

See the [bathymetry reader](../../../../src/io/w2bathymetry.cpp), [profile and time-series readers](../../../../src/io/w2timeseries.cpp) and [driver file assignments](../../../../apps/degray/main.cpp) when adapting a legacy case. General package imports use the geometry grammars in @ref fvq_meshtext.
