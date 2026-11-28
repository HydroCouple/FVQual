@page fvq_verification Verification and field evidence

## Match a diagnostic to the question

| Question | Comparison | Evidence to inspect |
|---|---|---|
| Does the free surface propagate at the right speed? | Fundamental seiche period T = 2L/√(gH) in a uniform, closed basin | Compare timing and amplitude over several oscillations. A small water-volume residual alone cannot identify a phase error |
| Does bathymetry induce artificial flow? | Still water over an uneven bed and stratified rest above sloping layers | Examine maximum velocity as well as surface elevation |
| Does an advected front stay sharp? | Uniform translation of a square pulse with an exact shifted solution | Compare width, peak, bounds, total mass and integrated absolute error for upwind and MUSCL + FCT. See @ref fvq_transport |
| Does density drive the internal mode correctly? | Two-layer internal seiche and lock-exchange front speed | Check the internal period, front arrival and response to mesh refinement |
| Are source and outlet schedules integrated correctly? | Independently integrate the piecewise-constant controls across irregular knots | Compare gross inputs, outputs and final storage with @ref fvq_application_ch1_operating_rules |
| Can the model predict a real temperature profile? | DeGray observed profiles matched in time and depth on common support | Examine errors by season and by depth, deep warming and mixed-layer timing. Record forcing, bathymetry, observation coverage and refinement |

To rerun the compiled suite and regenerate numerical benchmarks from the repository root:

~~~sh
cmake --build build --target fvqual_tests fvqual_capi_tests fvqual-verify --parallel
ctest --test-dir build --output-on-failure
build/verification/fvqual-verify verification/data.json
~~~

Configure with tests and verification enabled. Use GoogleTest for the compiled suite and a shared-library build to include the Python and observation-operator registrations. A NetCDF-enabled SDK and FVQual build exercise the layered file path. To include the external fixtures, set `FVQUAL_DEGRAY_DIR` to the DeGray `InputFiles` directory and `FVQUAL_BELLINGE_MESH` to the native Bellinge mesh. Use an SDK built with GDAL for its projected CRS. Check skipped tests alongside the pass count. See the [benchmark driver](../../../verification/scenarios.cpp) and [mesh qualification tests](../../../tests/test_meshqualification.cpp).

## What the field experiment established

The registered seasonal DeGray comparison reports 991 common supported temperature observations. Its original and corrected model runs gave root-mean-square errors of 7.45 °C and 8.04 °C respectively. Suppressing wind stress in a diagnostic run gave 2.82 °C. That experiment implicates wind-driven redistribution and mixing in the discrepancy. It does not establish that zero wind is a physically appropriate calibration. The heat audit tracks deep warming even with reduced shear mixing or removed prescribed inflow and withdrawal. The field acceptance gate remains open.

For an application, compare stored geometry and time axes with the observation operator, separate numerical refinement from parameter changes, and retain a withheld comparison when fitting parameters. The [DeGray study](../../../verification/degray/README.md) contains the run definitions, observations, numerical gates and qualifications.

## Reproduce the manual figures

Create the imported mesh, then run the operations and reactive compositions following @ref fvq_geometry, @ref fvq_application_ch1_operating_rules and @ref fvq_engine_ch3_files. Generate `verification/data.json` using the benchmark command above. With Python and Matplotlib installed, run:

~~~sh
python3 docs/manuals/figures/generate.py
~~~

The script reads the example mesh, compositions, recorded CSVs, benchmark output and the archived DeGray comparison summary. The generated SVGs ship with the manuals so a Doxygen build needs neither solver runs nor a plotting environment.

## Interpreting the analytical benchmarks

The benchmark driver contains nine cases. Ritter dam break tests a moving dry front in the external solver; quantify the front position as well as integrated depth error. A surface seiche tests the gravity-wave period. Steady wind setup tests the balance between stress and surface slope. A translated square pulse distinguishes boundedness from numerical diffusion. The internal seiche and lock exchange test the much slower density-driven wave and gravity-current front. The sudden stage drop tests the outgoing invariant. The radiating-end case measures reflected energy. The MacDonald case tests friction and bed pressure against a manufactured steady profile. See @ref fvq_flow_sources and [the nine scenario definitions](../../../verification/scenarios.cpp).

For any claimed improvement state the grid spacing, layer count, timestep control, observable, analytical or observational reference, error norm and response to refinement. A reduced norm in one configuration does not ensure convergence in another. The archived DeGray field summary and input hashes used by the sixth manual figure can be reconstructed as described in @ref fvq_application_ch4_degray.

## Checks the manuals cite

Every input example in @ref fvq_engine_ch2_input_file "Chapter 2" and the runnable cases in the
reference volumes are ctest tests labeled `docs-example` (`docs/manuals/examples/`); run them with
`ctest --test-dir build -L docs-example`. Each copies its folder into `build/docs-examples/<name>/`,
runs the `fvqual` commands it lists and checks the outcome, so a manual cannot show an input the
engine rejects. The reference chapters also cite these compiled tests:

| Test | What it establishes |
|---|---|
| `docs.example.hydro-wind-setup` | Wind setup in a closed basin against the analytic slope (hydrodynamics Chapter 11) |
| `tests/test_momentumgeometry.cpp`, `tests/test_conveyance.cpp`, `tests/test_grossturnover.cpp` | Momentum geometry, conveyance depths and gross-turnover limits |
| `CompletionReplay`, `CompletionCoupling` (`tests/test_completion.cpp`) | Replay and coupled-transfer completion with receipts |
| `verification/interfaces/vertical_cfl_selfreference.cpp` | The vertical Courant limit against a self-referenced solution |
| `tests/test_w2bathymetry.cpp` | CE-QUAL-W2 bathymetry import and mesh-volume gates |
| `ReactionFile.AFileAndATemplateProduceTheSameModel` (`tests/test_reactionfile.cpp`) | A reaction deck and the equivalent template build the same model |

