@page fvq_application_ch3_coupled_inflows Chapter 3: Replay and Couple SWMM Inflows

After creating the mesh in @ref fvq_geometry, run the recorded case. Its four-layer receiving basin shares the mesh used by the operations example.

~~~sh
build/apps/fvqual run examples/swmm_reservoir/composition.json
~~~

The [composition](../../../../examples/swmm_reservoir/composition.json) reads [inflow_series.json](../../../../examples/swmm_reservoir/inflow_series.json). It writes four time records to `examples/swmm_reservoir/output/reservoir.csv` and a manifest beside it. For each interval, compare the increments in `accepted_water`, `accepted_heat` and `accepted_tracer` with the corresponding frame. A packet carries integrated amounts. Multiplying those amounts by the interval a second time produces the wrong load.

For example, the first frame covers elapsed seconds 0 to 1 and places 0.01 m³, 502,320 J and 0.002 kg of tracer at the surface of column zero. On the freshwater heat basis of 1,000 kg/m³ and 4,186 J/(kg·K), that heat corresponds to a 12 °C inflow. The implied tracer concentration is 0.2 kg/m³. A recorded scenario can therefore be audited without a live donor.

## Prepare a live donor

Use the [native donor setup and composition](../../../../examples/swmm_reservoir/live) with a compatible host that loads both the OpenSWMM and FVQual components. The standalone FVQual runner handles the recorded receiver example. For a new site, establish the common epoch, identify donor outfalls and receiver columns, and assign nonnegative split weights that sum to one per mapped outfall. Confirm the fingerprint and face order of the receiving mesh. Declare the heat source or fixed inlet temperature and every transported mass species, including any explicit zero loads.

The donor books accepted outfall exports, emits one uniquely identified frame per interval and waits for the receiver's acknowledgment. The receiver applies water, heat and species together. Replaying the identical frame with its original ID returns its receipt. Reusing an ID with changed contents is an error. Compare interval receipts, the donor audit and the receiver's cumulative ledgers before interpreting local concentrations.

The documented Bellinge case exercises nine outfalls over six hours. Its basin geometry, placement and fixed 18 °C inlet temperature are synthetic. The bridge supports one-way positive exports to one receiver. Backwater feedback into SWMM and restart of both models from one durable checkpoint remain open. See the [coupling qualification](../../../../verification/swmm_coupling.py) and @ref fvq_status.
