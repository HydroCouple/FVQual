@page fvq_meshcase Build a three-face case from text files

This example takes a six-vertex survey through import, boundary assignment and a water and solute balance. Save the SWMM text from @ref fvq_meshtext as `basin.2dm` in a new case directory. Set `FVQUAL` to the absolute path of your built `fvqual` executable. Run these commands from the case directory.

~~~sh
"$FVQUAL" import-mesh basin.2dm basin.mesh.json \
  --crs LOCAL --datum synthetic-bed --elevation-kind bed-elevation
"$FVQUAL" inspect-mesh basin.mesh.json --report geometry.json
"$FVQUAL" mesh basin.mesh.nc --layers 3 --surface 0
~~~

The qualification report should give 6 nodes, 3 faces, 8 edges, 6 exterior edges, 1 mapped boundary, 1 connected domain, 1 boundary loop and 200 m² total area. The raw NetCDF inspection uses its command-line sigma settings. The run below sets its own nonuniform layer interfaces.

## Save the run document

Save [case.json](../../examples/three-face/case.json) beside the manifest. The only water input is a prescribed flux on the southern edge of the quad. The tracer starts at zero throughout the basin.

@verbinclude case.json

The path in `mesh.@uri` is relative to the run document. The path in the mesh manifest is relative to that manifest. Each numeric argument uses a `values` array, even for one number. The boundary uses the outer operations wrapper, then an array of conditions in `value`. Use a positive inward specific discharge in m²/s here. A source assigned directly to a column instead takes a total discharge in m³/s.

~~~sh
"$FVQUAL" run case.json
~~~

## Check the result independently

The basin starts with 1,000 m³. The mapped edge is 10 m long. Its volume input is 0.001 m²/s × 10 m × 4 s = 0.04 m³. At 0.002 kg/m³ it delivers 0.00008 kg of tracer. The cumulative boundary budget, basin inventory and final water volume provide three independent columns to inspect in the recorded output. Print the recorded endpoint values with the following command from the case directory.

~~~python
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
~~~

For the SMS version, import `basin-sms.2dm` to a fresh `basin-sms.mesh.json` using the same options, then change only the mesh URI. The explicit stage sets the same starting volume. The endpoint mapping remains `[0,1]` because the node record order was preserved. SMS supplies region tags without the SWMM Manning values, so a general comparison of velocity or momentum between the two files would also need matched roughness.
