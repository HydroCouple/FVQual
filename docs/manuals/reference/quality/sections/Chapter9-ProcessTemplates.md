@page fvq_quality_ref_ch9_templates Chapter 9: Process Templates

@tableofcontents

## 9.1 Purpose and scope

The reaction machinery of Chapters 6–8 is general. The process templates are three ready-made
constituent models built on it: water age, a first-order decaying constituent, and a dissolved-oxygen
and eutrophication model. They are **builders, not a second engine**: each registers species and then
installs readable rate-law strings, settling velocities and light coefficients through the same
`ReactionNetwork::addRate`, `SettlingSet::setVelocity` and `LightField::setSpecificAttenuation` calls a
user could make, and the installed laws can be inspected afterwards. Nothing a template installs is
beyond a hand-written deck.

The templates are a C++ API (`include/fvqual/kinetics/templates.h`). They are not reachable from a
composition document or the C API; a composition expresses the same models with a reaction deck, and
the test `ReactionFile.AFileAndATemplateProduceTheSameModel` requires the two routes to agree to
round-off. Every equation below is therefore also a recipe for a deck.

Each template works in two phases, matching the solver's lifecycle: `registerSpecies` before the state
store is allocated, and `configure` after the solver is initialized; then call
`InternalModeSolver::compileReactions`. Template parameters are **per day** (rates in 1/day, velocities
in m/day, areal fluxes in g/m²/day) and are converted to seconds by dividing by
\f$86{,}400\f$ (`kSecondsPerDay`), because every reference a modeler will consult quotes them per day and
SI in the struct would invite a silent factor of 86,400. Coefficients are written into the law text with
17 significant digits, so the round trip through text does not perturb them.

Below, \f$\Theta = \theta^{\,T - 20}\f$ is the Arrhenius-type temperature factor with \f$T\f$ the cell
temperature `__TEMPERATURE__` (°C) and \f$\theta\f$ the template's `temperatureTheta`; when
\f$\theta = 1\f$ exactly, the factor is omitted from the law text, so the model does not depend on a
registered temperature.

## 9.2 Water age

Water age \f$a\f$ (days, species `__AGE__`, kind Age) is the time since a parcel was last at the surface:
the cheapest diagnostic a reservoir model can carry, showing residence time, short-circuiting and the
reach of an inflow with no water-quality parameters to argue about.

\f[ \frac{\mathrm da}{\mathrm dt} = \frac{1}{86400} \quad \mathrm{(WATER)}, \qquad r^{S} = -\,k_s\,a\,h \quad \mathrm{(SURFACE)}, \qquad k_s = \frac{1}{\tau_s \cdot 86400} , \f]

with \f$\tau_s\f$ = `surfaceContactTime` (days, default 1/24, must be positive:
`the surface contact timescale must be positive`) and \f$h\f$ = `__THICKNESS__`. The surface law is areal,
so the engine multiplies it by the surface factor \f$1/h\f$ on a prism, and the written factor \f$h\f$ leaves
a relaxation \f$-k_s a\f$ that does not depend on how the column is sliced. In the surface cell age then
settles at \f$a \approx \tau_s\f$ (0.04 d at the default) instead of exactly zero. The relaxation is a
deliberate choice: a hard reset inside a split operator would make the surface layer's contribution
depend on its thickness and hand the integrator a discontinuity every step. Choose \f$\tau_s\f$ short
against the ages of interest — hours against weeks.

On a column with hypsography the surface factor is \f$A_0/V_0\f$ rather than \f$1/h_0\f$, so the effective
relaxation rate becomes \f$k_s h_0 A_0/V_0\f$, slightly larger than \f$k_s\f$ in a narrowing surface layer.

Inflows carry the age their source declares (zero unless set), withdrawals take the local age, and age
is transported like any species.

## 9.3 First-order decay

A single constituent \f$C\f$ (`id`, default `TRACER`; `units`, default g/m³; `initialValue`, default 0)
decaying at first order with temperature correction, optionally settling:

\f[ \frac{\mathrm dC}{\mathrm dt} = -\frac{k_{20}}{86400}\,\Theta\,C \quad \mathrm{(WATER)} , \f]

| Parameter | Symbol | Units | Default | Effect |
| --- | --- | --- | --- | --- |
| `decayRatePerDay` | \f$k_{20}\f$ | 1/day at 20 °C | 0 | 0 installs **no law**, so the constituent is conservative and untouched by the reaction step |
| `temperatureTheta` | \f$\theta\f$ | – | 1.047 | 1.0 removes the temperature dependence |
| `settlingVelocityPerDay` | \f$w_s\f$ | m/day | 0 | positive values settle the constituent (@ref fvq_quality_ref_ch6_settling) |
| `benthicId` | | – | empty | registered as a g/m² benthic store and set as the settling receiver; empty lets settled mass leave |

With \f$\theta = 1.047\f$ the rate at 30 °C is \f$1.047^{10} = 1.58\f$ times its 20 °C value, roughly doubling
over 15 °C: the standard BOD correction (Chapra, 1997). Negative rates are refused
(`decay and settling rates must be non-negative`).

For constant temperature and no transport the solution is \f$C(t) = C(0)\,e^{-k_{20}\Theta t/86400}\f$, the
check the tests apply.

## 9.4 Dissolved oxygen, carbonaceous demand, nutrients and algae

### 9.4.1 Structure

`DissolvedOxygenTemplate` installs the standard eutrophication model in the form QUAL2K and
CE-QUAL-W2 share (Chapra et al., 2008; Cole and Wells, 2006): oxygen driven by reaeration at the
surface, carbonaceous decay and nitrification in the water, sediment oxygen demand at the bed, and
algae that produce oxygen while growing and consume it while respiring. Species (all g/m³ unless
noted; ids configurable):

| Species | Default id | Registered when | Initial value |
| --- | --- | --- | --- |
| Dissolved oxygen | `DO` | always | `initialOxygen` = 9.0 |
| Carbonaceous BOD (as O₂) | `CBOD` | always | `initialCbod` = 0 |
| Ammonium (as N) | `NH4` | `includeNutrients` | `initialAmmonium` = 0 |
| Nitrate (as N) | `NO3` | `includeNutrients` | `initialNitrate` = 0 |
| Phosphate (as P) | `PO4` | `includeNutrients` | `initialPhosphate` = 0 |
| Algae (biomass) | `ALGAE` | `includeAlgae` | `initialAlgae` = 0 |
| Settled algae (g/m², benthic) | `algaeBenthicId`, empty | `includeAlgae` and a nonempty id | 0 |

Temperature is not registered by the template; it belongs to the hydrodynamics.

### 9.4.2 Rates

With the conversions \f$k_d\f$ = `cbodDecayPerDay`/86400, \f$k_n\f$ = `nitrificationPerDay`/86400,
\f$\mu\f$ = `algalGrowthPerDay`/86400, \f$k_r\f$ = `algalRespirationPerDay`/86400 and
\f$k_m\f$ = `algalMortalityPerDay`/86400, the process rates (g/m³/s) are

\f[ X = k_d\,\mathrm{CBOD}\,\Theta, \qquad N = k_n\,\mathrm{NH4}\,\Theta, \qquad R = k_r\,\mathrm{ALG}\,\Theta, \qquad M = k_m\,\mathrm{ALG}\,\Theta , \f]

\f[ B = \mu\,\Theta\,\frac{I}{K_I + I}\,\frac{\mathrm{PO4}}{K_P + \mathrm{PO4}}\,\mathrm{ALG}, \qquad G = B\,\frac{\mathrm{NH4} + \mathrm{NO3}}{K_N + \mathrm{NH4} + \mathrm{NO3}} , \f]

where \f$I\f$ = `__LIGHT__` (W/m²) and, without nutrients, the phosphorus and nitrogen factors are absent
(\f$G = B = \mu\Theta\,\frac{I}{K_I+I}\,\mathrm{ALG}\f$). The rate laws are

\f[ \frac{\mathrm d\,\mathrm{DO}}{\mathrm dt} = -X - a_{ON}\,N + a_{OA}\,G - a_{OA}\,R \;\; \mathrm{(WATER)}, \qquad r^{S}_{\mathrm{DO}} = \frac{v_a}{86400}\bigl(\mathrm{DO}_{\mathrm{sat}} - \mathrm{DO}\bigr), \qquad r^{B}_{\mathrm{DO}} = -\frac{\mathrm{SOD}}{86400}\,\Theta , \f]

\f[ \frac{\mathrm d\,\mathrm{CBOD}}{\mathrm dt} = -X + a_{OA}\,M , \f]

\f[ \frac{\mathrm d\,\mathrm{NH4}}{\mathrm dt} = -N - a_{NA}\,B\,\frac{\mathrm{NH4}}{K_N + \mathrm{NH4} + \mathrm{NO3}} + a_{NA}\,(R + M) , \f]

\f[ \frac{\mathrm d\,\mathrm{NO3}}{\mathrm dt} = N - a_{NA}\,B\,\frac{\mathrm{NO3}}{K_N + \mathrm{NH4} + \mathrm{NO3}} , \f]

\f[ \frac{\mathrm d\,\mathrm{PO4}}{\mathrm dt} = -a_{PA}\,G + a_{PA}\,(R + M) , \f]

\f[ \frac{\mathrm d\,\mathrm{ALG}}{\mathrm dt} = G - R - M , \f]

with the surface law installed only when \f$v_a > 0\f$ and the bed law only when SOD > 0. Algae also
settle at \f$w_a\f$ (m/day) into the optional benthic receiver and shade the kinetics light field with
specific attenuation \f$\alpha_A\f$.

| Parameter | Symbol | Units | Default |
| --- | --- | --- | --- |
| `saturation` | \f$\mathrm{DO}_{\mathrm{sat}}\f$ | g O₂/m³ | 9.0 |
| `reaerationVelocityPerDay` | \f$v_a\f$ | m/day | 2.0 |
| `sedimentOxygenDemandPerDay` | SOD | g O₂/m²/day | 1.0 |
| `cbodDecayPerDay` | | 1/day | 0.23 |
| `nitrificationPerDay` | | 1/day | 0.1 |
| `oxygenPerNitrogen` | \f$a_{ON}\f$ | g O₂/g N | 4.57 |
| `algalGrowthPerDay` | | 1/day | 2.0 |
| `algalRespirationPerDay` | | 1/day | 0.1 |
| `algalMortalityPerDay` | | 1/day | 0.1 |
| `algalSettlingPerDay` | \f$w_a\f$ | m/day | 0.1 |
| `lightHalfSaturation` | \f$K_I\f$ | W/m² | 100 |
| `nitrogenHalfSaturation` | \f$K_N\f$ | g N/m³ | 0.014 |
| `phosphorusHalfSaturation` | \f$K_P\f$ | g P/m³ | 0.002 |
| `algalLightAttenuation` | \f$\alpha_A\f$ | m²/g | 0.02 |
| `oxygenPerAlgae` | \f$a_{OA}\f$ | g O₂/g algae | 1.4 |
| `nitrogenPerAlgae` | \f$a_{NA}\f$ | g N/g algae | 0.08 |
| `phosphorusPerAlgae` | \f$a_{PA}\f$ | g P/g algae | 0.011 |
| `temperatureTheta` | \f$\theta\f$ | – | 1.047 (applied to every rate, including SOD) |
| `includeAlgae`, `includeNutrients` | | – | true, true |

Rate coefficients must be nonnegative (`rate coefficients must be non-negative`), and with algae the
half-saturation constants must be positive (`half-saturation constants must be positive`), which is what
keeps every limitation denominator away from zero.

### 9.4.3 Stoichiometric balances

The coefficients have to agree with one another or the budgets do not close; the template exists so
that they do. Two exact invariants follow from the laws, ignoring settling, reaeration and SOD:

\f[ \frac{\mathrm d}{\mathrm dt}\bigl(\mathrm{NH4} + \mathrm{NO3} + a_{NA}\,\mathrm{ALG}\bigr) = 0, \qquad \frac{\mathrm d}{\mathrm dt}\bigl(\mathrm{PO4} + a_{PA}\,\mathrm{ALG}\bigr) = 0 . \f]

The nitrogen uptake is split between ammonium and nitrate in proportion to availability without a
regularizer: the split reuses the half-saturation denominator, so the two uptake terms sum to exactly
\f$a_{NA}G\f$, the denominator cannot vanish, and nitrogen is conserved to round-off rather than to the size
of an epsilon. Respiration and mortality return nutrients directly to the inorganic pools, because there
are no organic nitrogen or phosphorus pools. With algae and nutrients off, \f$\mathrm{DO} - \mathrm{CBOD}\f$ is
conserved without exchange, and the model is Streeter–Phelps (1925) with a sediment demand.

### 9.4.4 What the template does not include

- Oxygen saturation is a constant, not a function of temperature, salinity or elevation.
- Reaeration is a constant transfer velocity, not a function of wind or current.
- No organic nitrogen or phosphorus pools, no silica, no zooplankton.
- Light limitation is Monod, with no photoinhibition (no Steele form).
- Growth uses `__LIGHT__`, which a C++ program must drive through the solver's `lightOptions()`
  (@ref fvq_quality_ref_ch3_light "Section 3.5"); the same model written as a deck and run from a
  composition has no light and no growth.

Each is expressible by hand on top of what the template installs.

## 9.5 Verification

| Test (`tests/test_templates.cpp` unless noted) | What it shows |
| --- | --- |
| `Templates.WaterAgeAdvancesOneDayPerDay` | Interior cells age exactly the elapsed 0.1 day to 10⁻⁹ |
| `Templates.WaterAgeIsHeldNearZeroAtTheSurface` | Surface age settles at \f$\tau_s\f$ within 5 % and below a tenth of the interior's |
| `Templates.TheSurfaceResetDoesNotDependOnLayerThickness` | The surface age is the same to 10⁻⁶ for different layerings |
| `Templates.DecayMatchesItsClosedFormInTheUnitsItWasGivenIn`, `Templates.TheTemperatureCorrectionIsTheOneTheLiteratureQuotes`, `Templates.AZeroRateInstallsNoLawAtAll` | Per-day units, the 1.047 correction against a 20 °C reference run, and no law for a zero rate |
| `Templates.SettlingAndItsBenthicReceiverAreWiredThrough`, `Templates.MisconfigurationIsRefused` | Settling and receiver wiring; refusals |
| `DissolvedOxygen.StreeterPhelpsMatchesTheAnalyticalDeficit` | One well-mixed layer: the deficit \f$D(t) = \frac{k_d L_0}{k_a - k_d}(e^{-k_d t} - e^{-k_a t}) + D_0 e^{-k_a t}\f$ to 10⁻⁶ of saturation |
| `DissolvedOxygen.OxygenMinusCarbonaceousDemandIsConservedWithoutExchange`, `DissolvedOxygen.NitrificationCostsTheStoichiometricOxygen`, `DissolvedOxygen.NitrogenAndPhosphorusBudgetsClose` | The invariants of Section 9.4.3 and the 4.57 g O₂/g N cost |
| `DissolvedOxygen.GrowthIsTheProductOfItsLimitationFactors`, `DissolvedOxygen.WithoutNutrientsGrowthIsLimitedByLightAlone`, `DissolvedOxygen.InTheDarkAlgaeOnlyLose`, `DissolvedOxygen.MisconfigurationIsRefused` | The growth law, its reduced form, darkness, and refusals |
| `ReactionFile.AFileAndATemplateProduceTheSameModel` (`tests/test_reactionfile.cpp`) | A deck and the decay template give identical results, both equal to \f$C_0 e^{-kt}\f$ to 10⁻⁸ |

## 9.6 Source map

| Step | File | Function |
| --- | --- | --- |
| Water age | `src/kinetics/templates.cpp` | `WaterAgeTemplate::registerSpecies`, `WaterAgeTemplate::configure` |
| First-order decay | `src/kinetics/templates.cpp` | `FirstOrderDecayTemplate::registerSpecies`, `FirstOrderDecayTemplate::configure` |
| Dissolved oxygen suite | `src/kinetics/templates.cpp` | `DissolvedOxygenTemplate::registerSpecies`, `DissolvedOxygenTemplate::configure` |
| Parameters and defaults | `include/fvqual/kinetics/templates.h` | `WaterAgeTemplate`, `FirstOrderDecayTemplate`, `DissolvedOxygenTemplate` |
