@page fvq_verification Verification and field evidence

## Match a diagnostic to the question

| Question | Comparison | Evidence to inspect |
|---|---|---|
| Does the free surface propagate at the right speed? | Fundamental seiche period T = 2L/√(gH) in a uniform, closed basin | Compare timing and amplitude over several oscillations. A small water-volume residual alone cannot identify a phase error |
| Does bathymetry induce artificial flow? | Still water over an uneven bed and stratified rest above sloping layers | Examine maximum velocity as well as surface elevation |
| Does an advected front stay sharp? | Uniform translation of a square pulse with an exact shifted solution | Compare width, peak, bounds, total mass and integrated absolute error for upwind and MUSCL + FCT. See @ref fvq_transport |
| Does density drive the internal mode correctly? | Two-layer internal seiche and lock-exchange front speed | Check the internal period, front arrival and response to mesh refinement |
| Are source and outlet schedules integrated correctly? | Independently integrate the piecewise-constant controls across irregular knots | Compare gross inputs, outputs and final storage with @ref fvq_operations |
| Can the model predict a real temperature profile? | DeGray observed profiles matched in time and depth on common support | Examine errors by season and by depth, deep warming and mixed-layer timing. Record forcing, bathymetry, observation coverage and refinement |

To rerun the compiled suite and regenerate numerical benchmarks from the repository root:

~~~sh
cmake --build build --target fvqual_tests fvqual_capi_tests fvqual-verify --parallel
ctest --test-dir build --output-on-failure
build/verification/fvqual-verify verification/data.json
~~~

Configure with tests and verification enabled. Use GoogleTest for the compiled suite and a shared-library build to include the Python and observation-operator registrations. A NetCDF-enabled SDK and FVQual build exercise the layered file path. To include the external fixtures, set `FVQUAL_DEGRAY_DIR` to the DeGray `InputFiles` directory and `FVQUAL_BELLINGE_MESH` to the native Bellinge mesh. Use an SDK built with GDAL for its projected CRS. Check skipped tests alongside the pass count. See the [benchmark driver](../../verification/scenarios.cpp) and [mesh qualification tests](../../tests/test_meshqualification.cpp).

## What the field experiment established

The registered seasonal DeGray comparison reports 991 common supported temperature observations. Its original and corrected model runs gave root-mean-square errors of 7.45 °C and 8.04 °C respectively. Suppressing wind stress in a diagnostic run gave 2.82 °C. That experiment implicates wind-driven redistribution and mixing in the discrepancy. It does not establish that zero wind is a physically appropriate calibration. The heat audit tracks deep warming even with reduced shear mixing or removed prescribed inflow and withdrawal. The field acceptance gate remains open.

For an application, compare stored geometry and time axes with the observation operator, separate numerical refinement from parameter changes, and retain a withheld comparison when fitting parameters. The [DeGray study](../../verification/degray/README.md) contains the run definitions, observations, numerical gates and qualifications.

## Reproduce the manual figures

Create the imported mesh, then run the operations and reactive compositions following @ref fvq_geometry, @ref fvq_operations and @ref fvq_start. Generate `verification/data.json` using the benchmark command above. With Python and Matplotlib installed, run:

~~~sh
python3 docs/manuals/figures/generate.py
~~~

The script reads the example mesh, compositions, recorded CSVs and benchmark output. The generated SVGs ship with the manuals so a Doxygen build needs neither solver runs nor a plotting environment.
