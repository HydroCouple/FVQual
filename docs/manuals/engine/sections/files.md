@page fvq_files Files, output items and reports

| Artifact | What travels with it | How to interpret it |
|---|---|---|
| Composition JSON | Mesh and forcing URIs, arguments, component ID, workflow, writer paths, run-manifest path | Reopen the original directory layout or update the URIs together |
| Imported mesh package | Metadata JSON plus its UGRID NetCDF companion | Keep projected CRS, elevation kind, vertical datum, units, original IDs and face ordering with the horizontal geometry |
| Reaction deck | Species definitions, concentrations, units, constants and scoped laws | Save the file as well as any constant overrides supplied by the composition |
| Recorded forcing | Dated event metadata and elapsed-time transfer frames | Preserve transfer IDs, amounts, receiving columns and species units for replay |
| CSV and run manifest | Numeric observations and the description of the run | Use the manifest to identify the component, completion status and associated files. CSV time is elapsed seconds for the standalone CLI |
| Layered UGRID file | 2D topology, layers, sigma coordinate and time-dependent quantities | Available through the library writer. Reconstruct time-specific elevations and read the declared coordinate units |

## Output dictionary

| Item or item family | Spatial support | Units and use |
|---|---|---|
| `eta`, `water_depth` | One value per face | m. Stage uses the model datum. Depth measures the wet column |
| `temperature`, `velocity_x`, `velocity_y`, `cell_volume` | Face-major, then surface-to-bed layer | °C, m/s, m/s, m³. Use actual cell volume at the same time when weighting a temperature or a concentration |
| A registered species ID | Layered field | Declared species units. Interpret an areal benthic state on its bed support |
| `water_volume`, `heat_inventory` | Basin total | m³ and J. Heat is relative to 0 °C. A nonzero initial heat inventory is expected |
| `inventory_<id>`, `accepted_<id>` | Basin total for recognized transported mass-concentration units | kg. Accepted amounts summarize the coupled transfers. Prescribed tributaries appear in the source ledger |
| `budget_<family>_<origin>_in/out` | Cumulative scalar per report | Origin is source, structure, boundary, coupled or transfer. Water, heat and mass use their own bases. Subtract the positive out magnitude when calculating net input |
| `budget_<family>_initial/residual` | Basin total | Initial reference and current closure discrepancy. Signed heat terms include shortwave, incoming longwave, back radiation, latent, sensible and prescribed heat |
| `accepted_transfer_id` | Protocol string | Look for it in the exchange receipt or component output. A numeric CSV carries the accepted amounts |

For concentration, 1 mg/L = 1 g/m³ = 0.001 kg/m³. For a benthic stock in g/m², multiply by the store's plan area and divide by 1,000 for kg. Summing values over layer indices does not perform either conversion. Unknown units retain the declared basis in the budget metadata. [Output registration](../../../../src/component/fvqualcomponent.cpp)

## Extract a profile that can be checked by hand

Run @ref fvq_operations, then execute the following from the repository root. This reads the final three cell temperatures from face zero and prints them in surface-to-bed order.

~~~python
import csv
from pathlib import Path

path = Path("examples/reservoir_operations/output/fields.csv")
with path.open() as stream:
    rows = list(csv.DictReader(stream))
end = max(float(row["time"]) for row in rows)
profile = {int(r["index"]): float(r["value"]) for r in rows
           if float(r["time"]) == end and r["item"] == "temperature"}
print(end, [profile[k] for k in range(3)])
~~~

For another face use indices starting at `face * layer_count`. For a time series at a fixed depth below the surface, reconstruct the elevation of the target and the cell centres at every recorded time. State whether you interpolated or selected the nearest cell. Reject targets outside the supported depths and record the number of valid comparisons. See @ref fvq_field.
