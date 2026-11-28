@page fvq_forcinginput Boundary, forcing and reaction input reference

- @subpage fvq_decks — complete weather, reaction and replay records plus legacy W2 input layouts.

A component operations argument has the form `{"schema":"fvqual.operations/1.0","section":"sources","value":[...]}`. The `section` must match the argument ID. For the C configuration API use top-level section values. Weather is an object, operations on multiple sites are arrays of records, and the inline reaction deck is text. The [operations example](../../../../examples/reservoir_operations/composition.json) supplies all seven sections.

| Section | Record contents and units |
|---|---|
| `sources` | Unique `id`, zero-based `column`, signed `discharge_m3_s`, optional `placement`, `elevation_m`, `width_m`, `withdrawal_angle_rad`, `temperature_c`, `concentrations` and `schedule` |
| `structures` | `id`, `type` (weir, orifice, pipe or pump), `column`. Use `crest_elevation_m`, `width_m`, `area_m2`, `coefficient`, `opening` (fraction) and `tailwater_elevation_m` for a rating. Pump and scheduling fields include `capacity_m3_s`, `scheduled_discharge_m3_s`, `start_elevation_m`, `stop_elevation_m`. Placement, `outlet_width_m`, inlet temperature and concentrations describe the water exchanged |
| `outlet_groups` | `id`, list of named structure `ports`, positive `demand_m3_s`, optional `blend` and `target_temperature_c`. A port belongs to at most one group |
| `open_boundaries` | `id`, `type`, `node_pairs` identifying unassigned exterior edges. Use `specific_discharge_m2_s` for inflow, `stage_m` for stage, optional `supercritical_depth_m`, incoming water temperature and species. Wall and transmissive conditions use the same edge mapping |
| `internal_transfers` | `id`, distinct `from_column` and `to_column`, `discharge_m3_s`, `from_placement`, `to_placement`, `from_elevation_m`, `to_elevation_m`, `width_m`. A transfer carries the material withdrawn |
| `meteorology` | Uniform or face-length arrays under `values`, optional `records`, bulk `coefficients`, and `solar_attenuation_m_inv`. Air and dew point in °C, wind in m/s, direction toward in radians, shortwave in W/m², pressure in Pa. Cloud and albedo are fractions |
| `reaction_deck` | A text string with newline-delimited sections. Declare the species used by source, boundary and settling records. See @ref fvq_reactions |

## Author schedules

Time zero initializes a scheduled column. Subsequent `time_s` values strictly increase and values hold to the next change. Source discharge, incoming temperature and named concentrations can vary. A structure can schedule opening, tailwater and requested discharge. A group can schedule demand and target temperature. A transfer schedules discharge. An open edge can schedule specific discharge or stage and its incoming scalar values. Keep a scheduled species present under the same ID at each row. In weather records an omitted variable retains its previous value.

Use a surveyed port elevation and an inlet water temperature when the depth of delivery matters. Surface, bed, uniform and elevation placement make different vertical source distributions. Density-matched placement is meaningful for incoming water. Selective withdrawal takes ambient properties from the contributing layers. Check the withdrawal and blending relations in @ref fvq_controls before interpreting a release as achieving a temperature target.

## Check a proposed load

A tributary delivering 0.02 m³/s with 5 mg/L of a conservative solute supplies 0.0001 kg/s, or 8.64 kg over one day. For a conservative species registered in kg/m³, enter 0.005, then compare the cumulative source input with 8.64 kg. For an exterior edge of length 10 m carrying the same water rate, enter 0.002 m²/s. Recheck the load if the boundary includes multiple edges, because the prescribed rate per metre applies along the mapped length. [Accepted keys and schedule validation](../../../../src/forcing/operationsconfiguration.cpp)
