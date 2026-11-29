@page fvq_quality_ref_ch3_light Chapter 3: Penetrating Radiation and Light

@tableofcontents

## 3.1 Purpose and scope

Shortwave radiation does not stop at the surface. The part that penetrates is absorbed over meters,
and the depth over which it is absorbed is what builds a thermocline; it is also the light that
algae grow on. FVQual computes irradiance down each column with a Beer–Lambert march. The same
class, `Kinetics::LightField`, is run twice per step with different inputs:

| Field | Purpose | Incident at the surface | Surface absorption | Background attenuation | Constituent shading | When marched |
| --- | --- | --- | --- | --- | --- | --- |
| Heating field (the solver's `solarField()`) | Heats the water | net shortwave \f$(1-\alpha_{\mathrm{sw}})S\f$ per column | \f$\beta\f$ = `surface_absorption` (default 0.45) | `solar_attenuation_m_inv` (default 0.45 1/m) | none | every step with meteorology enabled, in the surface-heat update |
| Kinetics field (the solver's `light()`) | The `__LIGHT__` field rate laws read | with meteorology enabled, the same net shortwave \f$(1-\alpha_{\mathrm{sw}})S\f$ per column, unless a C++ host sets `LightOptions.incidentShortwave` or `incidentPerColumn` | `LightOptions.surfaceAbsorption` (default 0.45) | `LightOptions.backgroundAttenuation` (default 0.25 1/m) | `[LIGHT]` coefficients per species | each step, just before the reactions, only when a rate law references `__LIGHT__` |

They are separate because heating follows the whole spectrum through clear water while
photosynthesis responds to the photosynthetically active band and is shaded by algae; one field
would force one attenuation to stand for both. Section 3.5 states where the kinetics field's light
comes from in composition runs.

How the absorbed heating energy changes cell temperature is in
@ref fvq_quality_ref_ch4_thermal_column; this chapter covers the optics.

## 3.2 Governing relation

Within a layer of constant attenuation \f$\gamma\f$ (1/m) the downward irradiance \f$I\f$ (W/m²)
decays as \f$\mathrm{d}I/\mathrm{d}z' = -\gamma I\f$, with \f$z'\f$ depth below the top of the layer.
Over a layer of thickness \f$h\f$ (m) the irradiance leaving the bottom is

\f[ I_{\mathrm{out}} = I_{\mathrm{in}}\, e^{-\tau}, \qquad \tau = \gamma h , \f]

and the layer mean is

\f[ \bar I = \frac{1}{h}\int_0^h I_{\mathrm{in}} e^{-\gamma z'}\,\mathrm{d}z' = I_{\mathrm{in}}\,\frac{1 - e^{-\tau}}{\tau} . \f]

The path is vertical: there is no solar-zenith or refraction correction to the path length, and the
field is a single spectral band.

## 3.3 Discretization: the march

`LightField::update` marches every column independently (in parallel over columns), surface to bed.
For column \f$c\f$ with incident irradiance \f$I^{\mathrm{inc}}_c\f$ and surface absorption fraction
\f$\beta\f$:

1. The surface keeps \f$\beta I^{\mathrm{inc}}_c\f$ (reported by `surfaceAbsorbed()`), and
   \f$I_0 = (1-\beta) I^{\mathrm{inc}}_c\f$ enters the water at interface 0.
2. For each layer \f$k = 0, \dots, L-1\f$ with cell \f$i = \mathrm{cell}(c,k)\f$:

   \f[ \gamma_i = \gamma_{\mathrm{bg}} + \sum_{s} \alpha_s\, C_{s,i}, \qquad \tau_i = \gamma_i h_i, \qquad \bar I_i = I_k\,\phi(\tau_i), \qquad I_{k+1} = I_k\, e^{-\tau_i} , \f]

   where \f$\gamma_{\mathrm{bg}}\f$ is the background attenuation, \f$\alpha_s\f$ the specific
   attenuation of species \f$s\f$ (only species given a coefficient contribute) and
   \f$\phi(\tau) = (1 - e^{-\tau})/\tau\f$.
3. \f$I_L\f$ is the irradiance reaching the bed.

Because the attenuation is piecewise constant, the recursion is exact rather than approximate: the
interface values equal \f$I_0 \exp(-\int \gamma\,\mathrm{d}z)\f$ to round-off, which is what the tests
check. The cell value is the layer mean, not the top-of-layer value. For a 1 m layer with
\f$\gamma = 0.5\f$ 1/m, 60.65 % of the entering irradiance leaves the bottom and the mean is 78.69 % of
the entering value; for a 2 m layer in turbid water the mean can be half the top value, and using the
top value would bias growth high, most in the surface layer.

The mean factor is evaluated as \f$\phi(\tau) = -\mathrm{expm1}(-\tau)/\tau\f$, and as the series
\f$1 - \tau/2\f$ when \f$\vert\tau\vert < 10^{-8}\f$. The naive form loses every significant digit as
\f$\tau \to 0\f$ and divides by zero at \f$\tau = 0\f$, which is an unlit or vanishingly thin layer.

The thickness \f$h_i\f$ is the layer thickness of the current geometry (after the step's surface
update). The march uses thickness only; on a column with depth-varying storage (hypsography) the
irradiance is per unit area of the horizontal plane at that depth, and the energy bookkeeping of
Section 3.4 brings in the interface areas.

## 3.4 The heating field and the energy it deposits

With meteorology enabled, `InternalModeSolver::applySurfaceHeatFlux` fills the incident irradiance
per column as the net shortwave \f$(1-\alpha_{\mathrm{sw},c}) S_c\f$, so albedo and incident radiation may
vary along the water body, sets the surface absorption to the single value \f$\beta\f$ of the
meteorology coefficients (the same number the surface flux uses, so the surface share
\f$q_{\mathrm{sw,s}}\f$ of @ref fvq_energy "Section 2.3" and the march agree) and the background
attenuation to the value given to `enableMeteorology`, then marches. No species shades the heating
field: suspended solids and algae do not reduce heating penetration in this version.

The energy absorbed in layer \f$k\f$ of a column per unit time is the power that enters its top less
the power that leaves its bottom:

\f[ P_k = I_k A_k - I_{k+1} A_{k+1} \quad \mathrm{(W)} , \f]

with \f$A_k\f$ the area of interface \f$k\f$. On a prismatic column \f$A_k = A_c\f$ and this is the
irradiance difference times the plan area. On a column with hypsography the area narrows with depth,
and \f$P_k\f$ also includes the radiation intercepted by the projected banks between the two
interfaces; FVQual absorbs that radiation in the water of that layer immediately, the same policy it
applies to radiation reaching the bed. The power reaching the bed, \f$I_L A_L\f$, is added to the bed
layer rather than lost. The surface share \f$\beta q_{\mathrm{sw}}\f$ enters the surface layer with the
rest of the surface flux. The three parts together return the whole net shortwave:

\f[ \beta\,q_{\mathrm{sw}} A_0 + \sum_{k=0}^{L-1} P_k + I_L A_L = q_{\mathrm{sw}} A_0 , \f]

which is why the ledger books the whole net shortwave, \f$\Delta t\,A_0 q_{\mathrm{sw}}\f$, as
`budget_heat_shortwave`. A shallow clear reservoir therefore does not quietly lose heat through its
floor.

The background attenuation sets how deep the heating reaches more than any other single number. The
W2 clear-water value for its `EXH2O` is near 0.25 1/m; the default here, 0.45 1/m, is the value used by
the DeGray driver (`apps/degray/main.cpp`). With 0.45 1/m, 36 % of the penetrating irradiance remains at 2.3 m and 1 % at
10 m.

## 3.5 The kinetics light field

The kinetics field supplies `__LIGHT__`, the layer-mean irradiance \f$\bar I_i\f$ (W/m²) in each cell,
to rate laws (@ref fvq_quality_ref_ch7_reactions). It is marched immediately before the reactions, from
the species field after transport, heat and settling, so self-shading reflects the constituents the
reactions are about to act on. It is marched only when a compiled rate law references `__LIGHT__`;
otherwise the march is work with no consumer and is skipped.

Each species can shade: a `[LIGHT]` deck row `species alpha` (or a template) sets \f$\alpha_s\f$ through
`LightField::setSpecificAttenuation`. The coefficient multiplies the concentration in the species'
own units, so \f$\alpha_s\f$ has units of m² per unit of species mass: 0.02 m²/g for algae stored in
g/m³ adds \f$0.02 \times 5 = 0.10\f$ 1/m at 5 g/m³, and the same algae stored in kg/m³ need 20 m²/kg. A
species without a coefficient does not shade. A negative coefficient is refused
(`specific attenuation must be non-negative`), since it would be a constituent that creates light
and could make the attenuation negative and the march grow without bound.

**Incident light in composition runs.** With meteorology enabled (a `met_air_temperature` series or a
`meteorology` section), the kinetics field is marched every step from the meteorology's net shortwave
\f$(1-\alpha_{\mathrm{sw}})S\f$ per column, the same sun the heating field receives, unless a C++
host has set `LightOptions.incidentShortwave` or `incidentPerColumn` itself. A composition whose
deck uses `__LIGHT__` without meteorology is refused when it is prepared
(`a rate law uses __LIGHT__, but no shortwave reaches the light field; give met_air_temperature or a meteorology section`),
since a dark light field would run and look plausible. The surface absorption and background
attenuation of the kinetics field remain fixed at 0.45 and 0.25 1/m for composition runs.
`ReactionNetworkSolver.MeteorologyShortwaveLightsTheKineticLightField` checks that the meteorology's
light and the same light passed by a host give the same result, and the `msg-light-dark` example the
refusal.

## 3.6 Numerical safeguards

- The mean factor uses `expm1` and a series below \f$\tau = 10^{-8}\f$; it stays in (0, 1] for every
  \f$\tau \ge 0\f$ and equals 1 at \f$\tau = 0\f$.
- Negative specific attenuations are refused at configuration. Negative concentrations, which a rate
  law can produce (@ref fvq_quality_ref_ch8_integration), are not guarded: they lower \f$\gamma_i\f$ and
  can make it negative locally.
- Each column's march is independent, so the parallel loop has no shared writes.

## 3.7 Assumptions and limitations

- One spectral band per field, a vertical path, and no dependence on solar elevation.
- The surface absorption fraction is one value for the water body.
- The heating field has no constituent shading; turbidity affects heating only through the
  background attenuation chosen for the run.
- Radiation intercepted by banks or reaching the bed is absorbed in the adjacent water at once; there
  is no sediment heat store.
- In composition runs the kinetics field takes its incident light from meteorology; its surface
  absorption and background attenuation are fixed (Section 3.5).
- Irradiance is uniform over the horizontal extent of a cell.

## 3.8 Verification

| Test (`tests/test_lightfield.cpp` unless noted) | What it shows |
| --- | --- |
| `LightField.TheMeanFactorIsAccurateAcrossTheWholeRange` | \f$\phi\f$ equals 1 at 0, matches the series to 10⁻¹⁵ for small \f$\tau\f$ and the closed form to 10⁻¹⁴, and stays in (0, 1] |
| `LightField.InterfaceIrradianceIsExactlyBeerLambert` | Interface values equal \f$I_0 e^{-\gamma z}\f$ to 10⁻¹² relative, and the surface keeps \f$\beta I^{\mathrm{inc}}\f$ |
| `LightField.CellValuesAreLayerMeansAndNotTopOfLayerValues` | Cell values are the exact layer means, between the bounding interface values |
| `LightField.AbsorbedEnergyAccountsForEverythingIncident` | Surface share + absorbed in water + reaching the bed = incident, to 10⁻¹² |
| `LightField.ConstituentsShadeWhatIsBelowThem`, `LightField.ASpeciesOnlyShadesIfItWasGivenACoefficient`, `LightField.ANegativeCoefficientIsRefused` | Shading by a bloom reduces light below it by the exact factor; an unlisted species does not shade; bad coefficients and indices are refused |
| `LightField.LayerMeansConvergeToThePointValueAtSecondOrder` | Refining layers, the error of the layer mean against the mid-point value falls by 3.5–4.5 per halving |
| `LightField.ADarkSurfaceLeavesTheColumnDark` | No incident light, no light anywhere |
| `ReactionNetworkSolver.LightLimitedGrowthUsesEachLayersOwnIrradiance` (`tests/test_reactionnetwork.cpp`) | Through the solver, with `lightOptions()` set by the test, growth in each layer uses that layer's mean irradiance to 10⁻⁶ |
| `HeatBudgetSolver.SunlightHeatsTheColumnAndNotJustTheSkin` (`tests/test_heatbudget.cpp`) | Under 800 W/m² for an hour every layer above the bed warms, monotonically less with depth |
| `Hypsography.SurfaceAndPenetratingSolarEnergyUseActualSurfaceAreaAndStorage` (`tests/test_hypsography.cpp`) | On a tapered column the heat gained equals the incident power on the actual surface area, and the shortwave ledger equals \f$100 \times 1000 \times 0.94\f$ J |

## 3.9 Source map

| Step | File | Function |
| --- | --- | --- |
| March, layer means, shading | `src/kinetics/lightfield.cpp` | `LightField::update`, `meanAttenuationFactor`, `LightField::setSpecificAttenuation` |
| Optical options | `include/fvqual/kinetics/lightfield.h` | `Kinetics::LightOptions` |
| Heating field and its deposition | `src/hydro/internalmode.cpp` | `InternalModeSolver::applySurfaceHeatFlux` |
| Kinetics field before the reactions | `src/hydro/internalmode.cpp` | `InternalModeSolver::step` |
| `[LIGHT]` coefficients from a deck | `src/kinetics/reactionfile.cpp` | `ReactionFile::configure` |
| Solar attenuation from operations | `src/forcing/operationsconfiguration.cpp` | `configureOperations` |
