@page fvq_application_ch4_degray Chapter 4: Seasonal Thermal Validation at DeGray Lake

**Question.** Can the model predict temperature by depth at the dam through spring warming, stratification and autumn cooling? Martin's 1987 USACE report documents an earlier CE-QUAL-W2 application at this site. The FVQual comparison below evaluates FVQual against the packaged observations. Martin's results belong to the historical W2 application. See @ref fvq_field_sources.

## Reconstruct the experiment

The legacy input supplies CE-QUAL-W2 segment lengths, layer widths, an initial profile, weather, inflow temperature, inflow discharge and release. The original longitudinal representation uses 30 columns. The 1980 comparison spans model days 64.5–358.7. Convert W2 cloud cover from tenths to a fraction and retain the source wind convention when projecting it onto the FVQual axes. In this example the input requests computed solar radiation. Keep the bathymetric datum and the elevation used for the initial volume in the run record. [Dataset and conversion record](../../../../verification/degray/README.md)

Build the `fvqual-degray` driver for legacy inputs. For example, run `build/apps/fvqual-degray /path/to/DeGray/InputFiles /path/to/new-output`. The daily scalar file and the temperature profiles are separate products. To reproduce the registered comparisons, use the seasonal configuration and review commands in the study record, including its observation path `prf_dam.npt`. A fresh basic driver run alone is a different experiment.

## Match observations before calculating error

At the dam, bracket each cast time with model reports, locate the sensor depth relative to the water surface, and interpolate between supported cell centres. Retain both target and sampled depth. Exclude extrapolated points and use the same observations when comparing model variants. The registered comparison has one measured station. Its 665 development points and 326 reserved points span different seasons. The reserved period was selected retrospectively.

For matched points define error as simulated minus observed. Bias is the mean error. RMSE is the square root of the mean squared error. Positive bias indicates overall warm predictions. The table reports values checked against the saved phase 5c review on **991 common points**.

| Run | Whole-period bias (°C) | Whole-period RMSE (°C) | Reserved RMSE (°C) |
|---|---:|---:|---:|
| Original solver | +5.33 | 7.45 | 7.43 |
| Corrected solver | +5.77 | 8.04 | 7.57 |
| Stable scalar mixing off | +3.47 | 5.29 | 6.02 |
| Stable viscosity off | +7.94 | 11.03 | 7.83 |
| Wind stress off | +0.17 | 2.82 | 3.72 |

All five entries passed the numerical checks recorded in the review. The heat-budget correction improves physical accounting while leaving a substantial positive deep-temperature bias. Removing wind is a diagnostic perturbation. Applying zero wind to future events would require independent physical justification. With only one observed station there is no independent spatial validation. A forecast study still needs surveyed geometry, forcing-quality assessment, a declared error target, and evaluation against independent observations. [Review computation](../../../../verification/degray/phase5c_review.py)

@image html fvq_degray.svg "DeGray dam temperature on the same 991 observations. The reserved subset comprises 326 points. These are archived seasonal comparisons." width=760px

The original dam-cast file SHA-256 is `6c637170683d49ff07c82fd509780dbbed76c9b73381e4148544eaa675f85491`. To audit the table, run `python3 docs/manuals/evidence/degray_summary.py /path/to/phase5c` against the registered study directory. The script intersects time/depth pairs across five runs, recomputes errors from simulated and observed temperatures, and compares its results with the archived diagnosis. The figure uses the resulting [summary and input hashes](../../evidence/degray-summary.json).
