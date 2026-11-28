@page fvq_quality_ref_ch2_surface_heat Chapter 2: Surface Heat Exchange

@tableofcontents

## 2.1 Purpose and scope

The surface heat exchange is the energy a water body gains from or loses to the atmosphere across
its free surface. FVQual computes it from meteorology with a bulk formulation in the CE-QUAL-W2
tradition (Cole and Wells, 2006): net shortwave, atmospheric longwave, back radiation, evaporative
(latent) loss and conductive (sensible) exchange. The exchange depends on the surface temperature it
changes: warmer water radiates and evaporates harder, which is the negative feedback that gives a
lake an equilibrium temperature. A prescribed flux has no such feedback.

This chapter gives the formula of each term, its coefficients and defaults, how the meteorological
variables reach it, and how often and where it is evaluated. The shortwave that is not absorbed at
the surface penetrates and is absorbed through the column (@ref fvq_quality_ref_ch3_light); how the
surface and penetrating energy change cell temperature is in @ref fvq_quality_ref_ch4_thermal_column.
The same wind also exerts a surface stress on the water; its formula is given here and its effect on
the flow is in the @ref fvq_hydrodynamics_reference_manual.

All fluxes are in W/m², positive into the water. Temperatures \f$T\f$ are in °C; the radiative terms
use absolute temperature \f$T + 273.15\f$ K.

## 2.2 How meteorology enters

The surface balance is inert until meteorology is enabled. Without it, the surface heat flux is a
prescribed constant (`InternalModeOptions.surfaceHeatFlux`, W/m², default 0, settable only through
the C API's `FVQ_Options.surfaceHeatFlux`), and with the default of zero there is no surface
exchange at all. Three routes enable and drive the bulk balance; a model uses exactly one weather
source, and combining the operations route with either of the others stops `prepare()` with
`Use either meteorology operations or the air-temperature series/input, so the weather source is unambiguous.`

| Route | Input (Engine Manual) | What it sets | Time behavior |
| --- | --- | --- | --- |
| Operations `meteorology` section | @ref fvq_engine_ch2_forcing "Section 2.4" | every variable below, uniform or one value per column, the formulation coefficients, and the solar attenuation | Records at `time_s` knots; each record's values are held until the next knot |
| `met_air_temperature` argument | @ref fvq_engine_ch2_arguments "Section 2.2" | air temperature only, uniform; all other variables keep their defaults | Interpolated at the solver time (in days) at the start of each coupling interval, then held for the interval |
| `air_temperature` exchange input | @ref fvq_engine_ch2_arguments "Section 2.2" | air temperature only, one value per column | Read at the start of each coupling interval; takes precedence over `met_air_temperature`, and acts only when meteorology has been enabled by the series or by an embedding program |

The operations route enables meteorology with the solar attenuation `solar_attenuation_m_inv`
(default 0.45 1/m); the `met_air_temperature` route enables it with the default 0.45 1/m. A `records`
array starts from the `values` object and then from the previous record, so a record need only list
what changes. `InternalModeSolver::advance` ends a step at every record time, so a record takes
effect exactly at its knot and the weather is piecewise constant in time.

The meteorological state (`Hydro::Meteorology`, carried per column by `Forcing::MeteorologyField`):

| Variable | Symbol | Units | Default | Operations key | Per column | Validation |
| --- | --- | --- | --- | --- | --- | --- |
| Air temperature | \f$T_a\f$ | °C | 20 | `air_temperature_c` | yes | > −273.15 |
| Dew point | \f$T_d\f$ | °C | 10 | `dew_point_c` | yes | > −273.15 |
| Wind speed at `wind_height_m` | \f$U\f$ | m/s | 2 | `wind_speed_m_s` | yes | ≥ 0 |
| Direction the wind blows toward, counterclockwise from +x | \f$\theta\f$ | rad | 0 | `wind_towards_rad` | yes | finite |
| Cloud fraction | \f$C\f$ | – | 0 | `cloud_fraction` | yes | in [0, 1] |
| Incident shortwave on a horizontal surface | \f$S\f$ | W/m² | 0 | `shortwave_w_m2` | yes | ≥ 0 |
| Atmospheric pressure | \f$p\f$ | Pa | 101,325 | `pressure_pa` | yes | > 0 |
| Shortwave albedo | \f$\alpha_{\mathrm{sw}}\f$ | – | 0.06 | `albedo` | yes | in [0, 1] |

The formulation coefficients are not observations of a place and are carried once for the whole
water body (`MeteorologyField.base`), under the operations key `coefficients`:

| Coefficient | Symbol | Units | Default | Key | Validation |
| --- | --- | --- | --- | --- | --- |
| Fraction of net shortwave absorbed at the surface (W2 `BETA`) | \f$\beta\f$ | – | 0.45 | `surface_absorption` | in [0, 1] |
| Water emissivity | \f$\varepsilon_w\f$ | – | 0.97 | `water_emissivity` | in [0, 1] |
| Fraction of atmospheric longwave reflected | \f$r_l\f$ | – | 0.03 | `longwave_reflection` | in [0, 1] |
| Wind-function constant | \f$a_e\f$ | W/(m²·Pa) | 0.06901 | `evaporation_a` | ≥ 0 |
| Wind-function coefficient | \f$b_e\f$ | W/(m²·Pa·(m/s)ⁿ) | 0.003450 | `evaporation_b` | ≥ 0 |
| Wind-function exponent | \f$n\f$ | – | 2 | `wind_exponent` | ≥ 0 |
| Height the stored wind refers to | \f$z_w\f$ | m | 10 | `wind_height_m` | > \f$z_0\f$ |
| Height the wind function is calibrated for | \f$z_e\f$ | m | 10 | `evaporation_height_m` | > \f$z_0\f$ |
| Aerodynamic roughness length | \f$z_0\f$ | m | 0.01 | `wind_roughness_m` | > 0 |
| Psychrometric coefficient at standard pressure | \f$\gamma_0\f$ | Pa/K | 66.1 | `psychrometric_pa_k` | > 0 |
| Air density (wind stress) | \f$\rho_a\f$ | kg/m³ | 1.225 | `air_density_kg_m3` | > 0 |
| Surface drag coefficient (wind stress) | \f$C_D\f$ | – | 0.0013 | `drag_coefficient` | ≥ 0 |

The validation messages are `<key> must be nonnegative`, `radiation fractions must be in [0,1]`,
`invalid meteorology heights, density or psychrometric coefficient`,
`wind and shortwave must be nonnegative`, `cloud and albedo must be fractions`,
`pressure must be positive`, `temperature must exceed absolute zero`,
`weather values must be finite`, `meteorology array must match reservoir column count`,
`weather records must increase from time_s = 0`, `solar attenuation must be nonnegative` and, for a
model without temperature, `meteorology requires temperature`. Their causes and fixes are in
@ref fvq_engine_appendix_a_messages.

## 2.3 The terms of the surface balance {#fvq_energy}

`ColumnPhysics::surface` evaluates every term from the meteorology of one column and the
temperature \f$T_s\f$ of that column's surface cell. The order below is the order of the code.

### 2.3.1 Shortwave

\f[ q_{\mathrm{sw}} = (1-\alpha_{\mathrm{sw}})\,S, \qquad q_{\mathrm{sw,s}} = \beta\, q_{\mathrm{sw}}, \qquad q_{\mathrm{sw,p}} = q_{\mathrm{sw}} - q_{\mathrm{sw,s}} . \f]

\f$q_{\mathrm{sw}}\f$ is the net shortwave after reflection, \f$q_{\mathrm{sw,s}}\f$ the part absorbed in
the surface layer (the near-infrared, absorbed within centimeters) and \f$q_{\mathrm{sw,p}}\f$ the part
that penetrates. Only \f$q_{\mathrm{sw,s}}\f$ belongs to the surface flux; the penetrating part is a
distributed source. Handing it to the surface layer would make the model stratify for a numerical
reason and mix down too readily. The albedo is a constant per column; it does not vary with sun
angle.

### 2.3.2 Atmospheric longwave

\f[ q_{\mathrm{lw}\downarrow} = (1-r_l)\;\varepsilon_a\;\sigma\,T_{a,K}^{4}\;\bigl(1 + 0.17\,\hat C^{2}\bigr), \qquad \varepsilon_a = 9.37\times 10^{-6}\,T_{a,K}^{2}, \f]

with \f$\sigma = 5.670374419\times 10^{-8}\f$ W/(m²·K⁴), \f$T_{a,K} = T_a + 273.15\f$ and
\f$\hat C = \min(\max(C,0),1)\f$. The clear-sky emissivity is Swinbank's (1963) air-temperature
formula; the cloud factor \f$1 + 0.17C^2\f$ is the correction CE-QUAL-W2 applies. The clamp on
\f$C\f$ is a second line of defense: cloud cover arrives in eighths, tenths and percent, and a value of
10 where 1 was meant would multiply the term by 18. The conversion belongs where the record is read;
the clamp keeps the term physical whatever arrives.

### 2.3.3 Back radiation

\f[ q_{\mathrm{lw}\uparrow} = -\,\varepsilon_w\,\sigma\,(T_s + 273.15)^{4} . \f]

This is the largest single loss, about 400 W/m² near 20 °C, and the term that makes the balance
self-limiting.

### 2.3.4 Evaporation (latent heat)

\f[ q_{\mathrm{e}} = -\,f(U_e)\,\bigl[e_s(T_s) - e_s(T_d)\bigr], \qquad f(U_e) = a_e + b_e\,U_e^{\,n}, \qquad e_s(T) = 610.78\,\exp\!\left(\frac{17.27\,T}{T + 237.3}\right) , \f]

where \f$e_s\f$ is the saturation vapor pressure over water (Pa) in the Tetens form given by Murray
(1967), and \f$e_s(T_d)\f$ is the actual vapor pressure of the air. The wind function \f$f\f$ is in
W/(m²·Pa), so \f$q_e\f$ is in W/m² without an explicit latent heat of vaporization. The defaults are
CE-QUAL-W2's DeGray wind function \f$9.2 + 0.46\,W^2\f$ W/(m²·mmHg) converted by
133.322 Pa/mmHg: \f$a_e = 9.2/133.322 = 0.06901\f$ and \f$b_e = 0.46/133.322 = 0.003450\f$. Check the
pressure unit of any imported wind function: a coefficient quoted per millibar is 100 Pa, per mmHg
133.322 Pa.

The wind \f$U_e\f$ is the stored wind brought to the height the wind function is calibrated for,
through the neutral logarithmic profile

\f[ U_e = \max(U, 0)\;\frac{\ln(z_e / z_0)}{\ln(z_w / z_0)} , \f]

applied only when \f$z_e \ne z_w\f$ and both heights exceed \f$z_0\f$. With an anemometer at 10 m,
\f$z_0 = 0.01\f$ m and a function calibrated at 2 m the factor is 0.767, and because the function is
quadratic the wind-driven part falls to 0.59 of its unadjusted value. Setting both heights equal (the
default) leaves the wind untouched. When \f$n = 1\f$ the code multiplies by \f$U_e\f$ directly; otherwise it
evaluates \f$U_e^{\,n}\f$ with `std::pow`.

Evaporation here is an energy loss only. No water leaves the column; the volume budget has no
evaporation term.

### 2.3.5 Conduction (sensible heat)

\f[ q_{\mathrm{h}} = -\,f(U_e)\;\gamma_0\,\frac{p}{101325}\;(T_s - T_a) . \f]

The sensible flux shares the wind function with the latent flux through the Bowen ratio
\f$q_h / q_e = \gamma (T_s - T_a)/(e_s(T_s) - e_s(T_d))\f$ (Bowen, 1926), with the psychrometric
coefficient scaled by pressure so that a high-altitude reservoir loses less heat by conduction.
Pressure enters nowhere else.

### 2.3.6 Totals

The code keeps two sums (`HeatFluxTerms`):

\f[ q_{\mathrm{surf}} = q_{\mathrm{sw,s}} + q_{\mathrm{lw}\downarrow} + q_{\mathrm{lw}\uparrow} + q_e + q_h , \qquad q_{\mathrm{tot}} = q_{\mathrm{surf}} + q_{\mathrm{sw,p}} . \f]

\f$q_{\mathrm{surf}}\f$ is what the surface cell receives directly (`surfaceNet`); \f$q_{\mathrm{tot}}\f$ is
the whole budget, used for the equilibrium temperature.

**Worked example.** Air 20 °C, dew point 12 °C, wind 2 m/s, clear night, surface water 22 °C,
default coefficients. Then \f$q_{\mathrm{lw}\downarrow} = 327.1\f$, \f$q_{\mathrm{lw}\uparrow} = -417.4\f$,
\f$f = 0.06901 + 0.00345 \times 2^2 = 0.0828\f$ W/(m²·Pa),
\f$e_s(22) - e_s(12) = 2643.8 - 1402.5 = 1241.3\f$ Pa, \f$q_e = -102.8\f$ and
\f$q_h = -0.0828 \times 66.1 \times 2 = -10.9\f$ W/m², for a net \f$q_{\mathrm{surf}} = -204.1\f$ W/m².
The surface cools.

## 2.4 Wind stress

The stress the wind exerts on the surface is derived from the same wind, so that supplying wind
supplies both the heat and the momentum it carries:

\f[ \vec{\tau} = \rho_a\, C_D\, \max(U,0)^{2}\,(\cos\theta,\ \sin\theta) . \f]

The stress uses the stored wind at \f$z_w\f$ with no height adjustment; the evaporation height affects
only the wind function. FVQual's direction convention is the direction the wind blows *toward*;
meteorological records and CE-QUAL-W2's `PHI` give the direction it comes *from*, and converting is
the job of whatever reads the record. Without meteorology, the stress is the constant
`InternalModeOptions.windStressX`/`windStressY` (C API `FVQ_Options`), default zero.

## 2.5 Equilibrium temperature

The equilibrium temperature \f$T_e\f$ is the surface temperature at which the whole budget vanishes,
\f$q_{\mathrm{tot}}(T_e) = 0\f$: the temperature a shallow, well-mixed body drifts to and stays at under
unchanging weather. Because \f$q_{\mathrm{tot}}\f$ decreases monotonically with \f$T_s\f$ (back
radiation, evaporation and conduction all increase with it and nothing else depends on it),
`equilibriumTemperature` brackets the root on [−50, 100] °C and bisects 200 times. If the bracket
holds no sign change it returns the violated end. The function is a diagnostic: the solver never
uses it, and the DeGray driver reports it. For the worked example's air (20 °C, dew point 12 °C,
2 m/s) the dark equilibrium is 12.4 °C and with 300 W/m² of sun 25.0 °C.

## 2.6 Solar position and computed shortwave

For a model whose meteorology has no radiation record, `clearSkySolarRadiation` computes the
shortwave on a horizontal surface, as CE-QUAL-W2 does when its `SROC` switch is off. It is used by
the DeGray driver (`apps/degray/main.cpp`), not by composition runs, which read
`shortwave_w_m2`. With \f$d\f$ the integer day of year, \f$t\f$ the local solar hour and
\f$\phi\f$ the latitude:

\f[ \delta = 23.45^{\circ}\,\sin\!\left(\frac{2\pi (284 + d)}{365}\right), \qquad \omega = 15^{\circ}\,(t - 12), \qquad \sin e = \sin\phi\sin\delta + \cos\phi\cos\delta\cos\omega , \f]

(declination after Cooper, 1969; the equation of time is neglected, which moves daily totals by
well under one percent), and for \f$\sin e > 0\f$

\f[ S = 1367\,\bigl(1 + 0.033\cos(2\pi d/365)\bigr)\,\sin e\;\, 0.7^{\,m^{0.678}}\;\bigl(1 - 0.65\,\hat C^{2}\bigr), \qquad m = \min(1/\sin e,\ 38) . \f]

The transmittance \f$0.7^{m^{0.678}}\f$ is the Meinel and Meinel (1976) air-mass fit; the cloud
reduction \f$1 - 0.65C^2\f$ is CE-QUAL-W2's; the air mass is capped at 38 because \f$1/\sin e\f$
diverges at the horizon, where the flux is negligible. `dayLength` returns
\f$24\arccos(-\tan\phi\tan\delta)/\pi\f$ hours at local noon's declination, clamped to 0 or 24 h
for polar night and day.

## 2.7 Discretization and order of operations

The balance is evaluated once per internal step per column, in `InternalModeSolver::applySurfaceHeatFlux`,
after the species have been transported (Chapter 1, step 11). It is explicit: each term uses the
surface temperature after transport and before the heat update, and the flux is held constant over
the step. The terms are evaluated column by column in parallel; the ledger is summed afterwards in
column order, so it is deterministic.

Explicit evaluation is exact when \f$T_s\f$ changes little over the step, which a surface layer of
ordinary thickness guarantees. The update of a surface layer of thickness \f$h_0\f$ is monotone while
\f$\Delta t\,\vert\partial q_{\mathrm{surf}}/\partial T_s\vert < \rho_0 c_p h_0\f$. At the worked
example's state \f$\partial q/\partial T_s \approx -24\f$ W/(m²·K), and in a strong wind about −60, so
at the default maximum step of 300 s the condition holds for surface layers thicker than about
2–5 mm. The code does not check it; sigma layers that thin occur only at near-zero depth, which the
internal mode does not allow.

The energy entering in a step is recorded per term in the ledger, in joules, using the area of the
column's surface interface \f$A_0\f$: `budget_heat_shortwave` \f$= \sum \Delta t\,A_0\,q_{\mathrm{sw}}\f$
(the whole net shortwave, since all of it is absorbed in the water), `budget_heat_longwave_in`,
`budget_heat_back_radiation`, `budget_heat_latent`, `budget_heat_sensible`, and
`budget_heat_prescribed` for the prescribed-flux path. See
@ref fvq_quality_ref_ch4_thermal_column "Section 4.5".

## 2.8 Numerical safeguards

- Cloud fraction is clamped to [0, 1] inside the longwave term.
- A negative wind is treated as zero in both the wind function and the stress.
- The height adjustment is skipped unless \f$z_e \ne z_w\f$ and both exceed \f$z_0\f$; the operations
  route refuses heights at or below \f$z_0\f$.
- The equilibrium bisection cannot diverge: it is bounded to [−50, 100] °C.
- The operations parser refuses non-finite values, negative wind and shortwave, cloud and albedo
  outside [0, 1], and nonpositive pressure.

## 2.9 Assumptions and limitations

- **Bulk, neutral exchange.** The wind function has no atmospheric-stability correction; a warm lake
  under cold air evaporates no faster than the function says.
- **Humidity from the dew point only.** There is no relative-humidity or wet-bulb input.
- **No ice, no evaporative water loss, no rain heat.** Evaporation removes energy and no water;
  precipitation is not a meteorological variable.
- **Clear-sky emissivity from air temperature alone** (Swinbank). It does not use vapor pressure, as
  Brutsaert-type formulas do.
- **Constant albedo** per column; no dependence on solar elevation.
- **Uniform optical constants.** \f$\beta\f$ is one value for the whole water body, because the heating
  field of @ref fvq_quality_ref_ch3_light reads the same value; making it vary per column would split
  the surface and penetrating shares inconsistently.
- **Calibration.** \f$a_e\f$, \f$b_e\f$ and \f$n\f$ are the least universal part of the balance and the
  first to recalibrate per site, together with their reference height.

## 2.10 Verification

| Test | What it shows |
| --- | --- |
| `HeatBudget.SaturationVapourPressureMatchesKnownValues` (`tests/test_heatbudget.cpp`) | \f$e_s\f$ within 0.5 % of textbook values at 0, 10, 20, 30 °C and monotone from −20 to 45 °C |
| `HeatBudget.TheTermsAreTheRightSizeAndNotJustSelfConsistent` | Each term against magnitudes from outside the code: back radiation 350–450 W/m², latent flux 40–250 W/m² at a 1.2 kPa deficit, wind function 0.04–0.20 W/(m²·Pa). The gate was added after a wind function eight times too small passed 247 self-consistent tests and only a whole-reservoir run exposed it |
| `HeatBudget.TheBudgetIsSelfLimiting`, `HeatBudget.WarmWaterUnderAColdNightSkyLosesHeat` | The total falls monotonically with surface temperature; the sign of every term on a cold night |
| `HeatBudget.SunlightIsSplitBetweenTheSurfaceAndTheColumn` | \f$q_{\mathrm{sw}} = 0.94 S\f$, surface share \f$\beta\f$, and \f$q_{\mathrm{tot}} - q_{\mathrm{surf}} = q_{\mathrm{sw,p}}\f$ exactly |
| `HeatBudget.EquilibriumTemperatureIsWhereTheFluxVanishes`, `HeatBudget.EquilibriumTemperatureStaysInPhysicalBounds` | \f$\vert q_{\mathrm{tot}}(T_e)\vert < 10^{-6}\f$ W/m², the flux restores toward \f$T_e\f$ from either side, and \f$T_e\f$ stays within physical bounds of the air temperature |
| `HeatBudget.AnOutOfRangeCloudFractionCannotRunAway` | Cloud values of 8, 10 and 100 give no more longwave than a fully overcast sky |
| `HeatBudget.TheEvaporativeWindIsBroughtToItsOwnReferenceHeight`, `HeatBudget.EqualReferenceHeightsLeaveTheWindFunctionUntouched`, `HeatBudget.MomentumStressIgnoresTheEvaporationHeight` | The profile factor 0.767, the latent-flux ratio equal to the wind-function ratio to 10⁻⁹, no change with equal heights, and no leak into the stress |
| `SolarRadiation.*` (6 tests) | Declination at solstices and equinoxes, 12 h days at the equator and polar day and night, zero radiation at night with a noon peak, seasonal and cloud ordering, a quadratic wind function, and a computed radiation series driving the balance |
| `HeatBudgetSolver.AShallowColumnDriftsToTheEquilibriumTemperature`, `HeatBudgetSolver.TheColumnDoesNotOvershootFromAboveEither` | A one-layer 0.25 m column under fixed weather reaches \f$T_e\f$ within 0.5 °C from 4 °C below and above |
| `HeatBudgetSolver.TheBudgetIsInertUntilItIsEnabled` | Meteorology has no effect until enabled |
| `WindStress.TheSameWindDrivesBothHeatAndMomentum` (`tests/test_forcingfield.cpp`) | One wind reaches both consumers |
| `ReservoirOperations.HeatTermsAndSettlingBedBasisCloseWithScheduledWeatherAndReactions` (`tests/test_operations.cpp`) | With a shortwave record of 100 then 200 W/m² switching at 0.3 s, `budget_heat_shortwave` equals the independently integrated \f$100 \times 0.94 \times (100\times 0.3 + 200 \times 0.7)\f$ J to 10⁻⁸, and the heat residual closes |

The field test of the assembled balance is the DeGray Lake seasonal comparison,
@ref fvq_application_ch4_degray.

## 2.11 Source map

| Step | File | Function |
| --- | --- | --- |
| Terms of the balance | `include/fvqual/hydro/columnphysics.h` | `ColumnPhysics::surface`, `ColumnPhysics::vapour` |
| Public evaluation, stress, equilibrium, solar geometry | `src/hydro/heatbudget.cpp` | `surfaceHeatFlux`, `windStress`, `equilibriumTemperature`, `solarPosition`, `clearSkySolarRadiation`, `dayLength` |
| Coefficients and defaults | `include/fvqual/hydro/heatbudget.h` | `Hydro::Meteorology` |
| Per-column weather | `src/forcing/forcingfield.cpp` | `MeteorologyField::at`, `MeteorologyField::setUniform` |
| Operations parsing | `src/forcing/operationsconfiguration.cpp` | `configureOperations`, `weatherFields` |
| Series and input routes | `src/component/fvqualcomponent.cpp` | `FVQualComponent::prepare`, `FVQualComponent::update` |
| Evaluation in the step | `src/hydro/internalmode.cpp` | `InternalModeSolver::applySurfaceHeatFlux`, `InternalModeSolver::step` |
