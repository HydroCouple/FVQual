@page fvq_quality_ref_ch4_thermal_column Chapter 4: The Thermal Column

@tableofcontents

## 4.1 Purpose and scope

This chapter follows heat through one water column in one internal step: how temperature is
carried, mixed vertically, heated at the surface and below it, and accounted, and how FVQual audits
the heat budget cell by cell. It closes with the controlled single-column experiment
(`Hydro::ThermalColumnTrace`), a closed column run through the real solver and reproduced by an
independent single-column step whose derivatives are computed in
@ref fvq_quality_ref_ch10_derivatives.

The surface exchange terms are in @ref fvq_quality_ref_ch2_surface_heat and the optics in
@ref fvq_quality_ref_ch3_light. How the resulting density acts on the flow, and how the vertical
diffusivity is computed from stratification and shear, are in the
@ref fvq_hydrodynamics_reference_manual.

## 4.2 Governing equation

Temperature \f$T\f$ (°C) obeys the advection–diffusion equation with a radiative source,

\f[ \rho_0 c_p \left( \frac{\partial T}{\partial t} + \nabla\cdot(\mathbf{u}T) \right) = \rho_0 c_p\,\nabla_h\cdot(K_h\nabla_h T) + \rho_0 c_p\,\frac{\partial}{\partial z}\!\left(K_z\frac{\partial T}{\partial z}\right) - \frac{\partial I}{\partial z} , \f]

with \f$I(z)\f$ the downward penetrating shortwave of Chapter 3 (W/m²), \f$K_h\f$ and \f$K_z\f$ the
horizontal and vertical eddy diffusivities (m²/s), and the boundary conditions

\f[ \rho_0 c_p K_z \frac{\partial T}{\partial z}\Big|_{\mathrm{surface}} = q_{\mathrm{surf}}, \qquad \rho_0 c_p K_z \frac{\partial T}{\partial z}\Big|_{\mathrm{bed}} = 0, \qquad I(\mathrm{bed}) \mathrm{\ absorbed\ in\ the\ bed\ layer} . \f]

\f$q_{\mathrm{surf}}\f$ is the surface flux of @ref fvq_energy "Section 2.3". There is no heat flux into
or out of the sediment. Inflows, withdrawals and boundaries add their own heat
(@ref fvq_quality_ref_ch5_transport "Section 5.8").

## 4.3 Order of the heat operations in a step

Within `InternalModeSolver::step`, temperature changes in four places:

1. **Transport** (`InternalModeSolver::transportScalars`). Temperature is one of the transported
   species and takes the same path as a tracer: transfer and boundary compositions, source loads,
   advection with MUSCL and flux correction, horizontal diffusion when `horizontal_diffusivity_m2_s`
   is positive, and the implicit vertical diffusion with the step's \f$K_z\f$.
2. **Surface heat** (`InternalModeSolver::applySurfaceHeatFlux`), evaluated at the surface
   temperature left by step 1.
3. **Reactions**, if a deck gives `__TEMPERATURE__` a rate law. No built-in process changes
   temperature here.
4. **Density** is then recomputed from the new temperature for the next step.

The diffusion is therefore computed before the surface heat is added, and the surface heat enters the
surface layer as a single explicit increment; it is mixed down by the next step's diffusion. With
the default 300 s maximum step and ordinary layer thicknesses this lag is small, and it is the price
of keeping the vertical solve identical for every species.

## 4.4 Applying the heat to cells

### 4.4.1 With meteorology enabled

For column \f$c\f$ and layer \f$k\f$ with cell \f$i\f$, let \f$I_k\f$ be the heating-field irradiance at
interface \f$k\f$ (Chapter 3) and \f$q_{\mathrm{surf}}\f$ the surface flux of the column. On a prismatic
column (no hypsography) the code adds

\f[ \Delta T_i = \frac{\Delta t}{\rho_0 c_p h_i}\Bigl[\,(I_k - I_{k+1}) + \delta_{k,0}\,q_{\mathrm{surf}} + \delta_{k,L-1}\,I_L\Bigr] , \f]

and on a column with hypsography, where interface areas \f$A_k\f$ differ,

\f[ \Delta T_i = \frac{\Delta t}{\rho_0 c_p V_i}\Bigl[\,I_k A_k - I_{k+1} A_{k+1} + \delta_{k,0}\,q_{\mathrm{surf}} A_0 + \delta_{k,L-1}\,I_L A_L\Bigr] . \f]

\f$\delta\f$ is the Kronecker delta. In both forms the surface layer receives the whole surface flux
(longwave both ways, latent, sensible and the shortwave stopped at the surface), every layer receives
the shortwave it absorbs, and the bed layer also receives what reaches the bed. On a tapered column
the difference \f$I_k A_k - I_{k+1}A_{k+1}\f$ includes the radiation intercepted by the projected banks
between the two interfaces, absorbed in that layer's water. The energy added to a column in a step is
therefore \f$\Delta t\,A_0\,(q_{\mathrm{surf}} + q_{\mathrm{sw,p}}) = \Delta t\,A_0\,q_{\mathrm{tot}}\f$
exactly. The new volume \f$V_i\f$ and thickness \f$h_i\f$ (after the step's surface update) are used.

### 4.4.2 With a prescribed flux

With meteorology disabled and `InternalModeOptions.surfaceHeatFlux` \f$= q_p \ne 0\f$ (C API
`FVQ_Options.surfaceHeatFlux`), only the surface layer is heated:

\f[ \Delta T_{0} = \frac{\Delta t\, q_p}{\rho_0 c_p h_0} \ \mathrm{(prism)}, \qquad \Delta T_0 = \frac{\Delta t\, q_p A_0}{\rho_0 c_p V_0} \ \mathrm{(hypsography)} , \f]

and \f$\Delta t\,A_0\,q_p\f$ is booked as `budget_heat_prescribed`. There is no feedback: a prescribed
flux can drive a column past any physical temperature. With neither meteorology nor a nonzero
prescribed flux, the surface is adiabatic.

**Worked check.** A single 5 m layer of plan area 100 m² at 10 °C with \f$q_p = 100\f$ W/m² for
10 s gains \f$100 \times 100 \times 10 = 10^{5}\f$ J, and its inventory \f$\sum T V\f$ rises by
\f$10^5/(1000 \times 4186) = 0.0239\f$ °C·m³ (`ReservoirOperations.PrescribedHeatHasAnIndependentEnergyOracle`).

## 4.5 Vertical diffusion of heat

Heat diffuses vertically by the implicit, conservative tridiagonal solve that every species uses
(@ref fvq_quality_ref_ch5_transport "Section 5.10"). In heat terms the upward flux through interior
interface \f$k\f$ of a column over the step is

\f[ Q_k^{\uparrow} = \Delta t\,\rho_0 c_p\,K_{z,k}\,A_k\,\frac{T_{k} - T_{k-1}}{\frac{1}{2} (h_{k-1} + h_k)} \quad \mathrm{(J)}, \f]

evaluated at the end-of-step temperatures (backward Euler), where \f$T_k\f$ is the layer below the
interface and \f$T_{k-1}\f$ the layer above. \f$K_{z,k}\f$ is computed by the hydrodynamics at the start
of the step from the density and shear profiles (Richardson-number damping by default, with
background diffusivity 10⁻⁷ m²/s and convective mixing 0.1 m²/s where the column is statically
unstable; see the @ref fvq_hydrodynamics_reference_manual). The solve has no flux at the surface and
bed interfaces; the surface flux of Section 4.4 is the only surface boundary condition.

**Worked check.** Two layers of a tapered column (volumes 160 and 80 m³, interface area 60 m²
between them, spacing 2 m), \f$K_z = 0.1\f$ m²/s, \f$\Delta t = 10\f$ s, temperatures 20 °C over 10 °C: the
conductance is \f$\Delta t K_z A / \Delta z = 30\f$ m³, the implicit solve moves 192 °C·m³ of heat
downward, and the total of 4,000 °C·m³ is unchanged
(`Hypsography.VerticalDiffusionUsesInterfaceAreaAndUnequalCellVolumes`).

## 4.6 The heat ledger and the cell heat audit

### 4.6.1 The ledger

The process ledger of @ref fvq_quality_ref_ch5_transport "Section 5.12" carries temperature in
°C·m³, published in joules through \f$\rho_0 c_p\f$, with the six surface terms in joules:

| Output | Content |
| --- | --- |
| `heat_inventory` | \f$\rho_0 c_p \sum T_i V_i\f$ now (J) |
| `budget_heat_initial` | the same at initialization |
| `budget_heat_shortwave` | \f$\sum \Delta t\,A_0\,q_{\mathrm{sw}}\f$, the whole net shortwave |
| `budget_heat_longwave_in`, `budget_heat_back_radiation`, `budget_heat_latent`, `budget_heat_sensible` | \f$\sum \Delta t\,A_0 \times\f$ the term |
| `budget_heat_prescribed` | \f$\sum \Delta t\,A_0\,q_p\f$ |
| `budget_heat_<origin>_in`, `budget_heat_<origin>_out` | heat carried by sources, structures, boundaries, coupled inflows and transfers |
| `budget_heat_reaction`, `budget_heat_settling` | change by rate laws on `__TEMPERATURE__`; settling (zero unless a deck settles temperature) |
| `budget_heat_residual` | inventory less everything above |

### 4.6.2 The cell audit

`InternalModeOptions.auditHeatTransport` (C++ API; `FVQUAL_HEAT_AUDIT=1` for the `fvqual-degray`
driver) adds a cumulative per-cell heat audit (`HeatTransportAudit`) in joules, on fixed cell
identities that move with the sigma grid:

| Field | Per | Meaning |
| --- | --- | --- |
| `initial` | cell | \f$\rho_0 c_p T_i V_i\f$ at initialization |
| `horizontalAdvection`, `verticalAdvection`, `sources` | cell | the exact admitted advective amounts of each step (low order plus admitted correction) and the source loads, recorded inside the advection operator |
| `horizontalDiffusion`, `verticalDiffusion` | cell | \f$\rho_0 c_p V_i^{n+1}\,\Delta T_i\f$ across each diffusion operator |
| `surface` | cell | the same across the surface heat update |
| `other` | cell | the same across everything after it (rate laws on temperature) |
| `upwardAdvection`, `upwardDiffusion` | interface | heat carried upward through each interface (J, positive up) |

Because advection records amounts rather than temperature changes, and every later operator acts at
the new volume, the audit closes exactly for every cell:
\f$\rho_0 c_p T_i V_i = \texttt{initial} + \sum(\mathrm{all\ terms})\f$. The audit observes the operators
without changing them, and it is captured by solver checkpoints and restored with them. The script
`verification/degray/heat_transport_review.py` closes saved DeGray ledgers independently and
attributes the seasonal heat content to advection, diffusion and surface exchange.

## 4.7 Temperature at the boundaries of the domain

Water entering the domain brings its own temperature and water leaving takes the local one:

- **Sources and structures** carry `temperature_c`, which defaults to **10 °C** when omitted; a
  tributary without a stated temperature enters at 10 °C, not at the reservoir's temperature.
- **Withdrawals** (negative discharges) leave at the placement-weighted temperature of the cells they
  draw from.
- **Open boundaries** carry `temperature_c` when given and otherwise the placement-weighted ambient
  temperature, so an unconfigured boundary is thermally transparent.
- **Coupled inflows** carry heat in joules relative to 0 °C; the receiver converts it to a temperature
  \f$E/(\rho_0 c_p V)\f$ of the arriving water.
- **Internal transfers** deliver the mean temperature their intake draws.

The arithmetic is the same as for every species and is in
@ref fvq_quality_ref_ch5_transport "Section 5.8".

## 4.8 The controlled thermal column

### 4.8.1 What it is

`Hydro::ThermalColumnTrace` is a controlled experiment on one closed, always-wet column, built to
measure the sensitivity of a temperature and current profile to the weather and the mixing
parameters. It is not a reservoir adjoint: it has no horizontal flow, no sources, no reactions and
no settling, and it refuses any configuration outside that regime. Its value is that it runs the real
`InternalModeSolver` and, alongside it, an independent single-column step that is checked against the
real one to 2 × 10⁻¹⁰ before any derivative is taken.

The column is square in plan with area \f$A\f$ and depth \f$D\f$, divided into \f$L\f$ equal layers of
thickness \f$\Delta z = D/L\f$. Its storage narrows linearly with depth through a hypsography curve
from \f$f A\f$ at the bed to \f$A\f$ at the surface, so interface \f$k\f$ has area

\f[ A_k = A\left(1 - (1 - f)\frac{k}{L}\right), \qquad V_k = \frac{1}{2} (A_k + A_{k+1})\,\Delta z . \f]

| Configuration (`ThermalColumnConfiguration`) | Default | Valid range |
| --- | --- | --- |
| `layers` \f$L\f$ | 8 | 1–64 |
| `depth` \f$D\f$ (m) | 10 | > 0 |
| `area` \f$A\f$ (m²) | 10,000 | > 0 |
| `bedAreaFraction` \f$f\f$ | 0.35 | (0, 1] |
| `dt` (s), `duration` (s) | 30, 3600 | > 0; at most 10,000 steps |
| `checkpointStride` | 0 (= \f$\lceil\sqrt{N}\rceil\f$ for \f$N\f$ steps) | ≥ 0 |
| `options` | Manning 0, Coriolis 0, upwind advection, background diffusivity 10⁻⁵ m²/s | Manning, Coriolis, horizontal mixing must be 0; upwind; Richardson mixing |
| `weather` | 250 W/m² shortwave, 3 m/s wind, other `Meteorology` defaults | — |

A configuration outside these ranges is refused with
`thermal column requires a finite closed fixed-step column, upwind, Richardson mixing, zero bed friction/Coriolis/horizontal mixing`.

The state is \f$\mathbf{x} = (T_0..T_{L-1},\ u'_0..u'_{L-1},\ v'_0..v'_{L-1})\f$, temperature and the
two velocity components with their layer mean removed (a closed column has no net transport, so only
the shear is meaningful). The default initial state is \f$T_k = 22 - 10(k + \frac{1}{2})/L\f$ °C,
\f$u'_k\f$ from \f$0.03\cos(\pi(k+\frac{1}{2})/L)\f$ m/s and \f$v'_k = 0\f$. The 18 parameters, in order:

| # | Name | Units | Default |
| --- | --- | --- | --- |
| 0 | `wind_speed_m_s` | m/s | weather wind (3) |
| 1 | `wind_direction_rad` | rad | 0 |
| 2 | `air_temperature_c` | °C | 20 |
| 3 | `dew_point_c` | °C | 10 |
| 4 | `shortwave_w_m2` | W/m² | 250 |
| 5 | `cloud_fraction` | – | 0 |
| 6 | `neutral_viscosity_m2_s` | m²/s | 0.01 |
| 7 | `background_viscosity_m2_s` | m²/s | 10⁻⁶ |
| 8 | `background_diffusivity_m2_s` | m²/s | 10⁻⁵ |
| 9 | `stable_viscosity_scale` | – | 1 |
| 10 | `stable_diffusivity_scale` | – | 1 |
| 11 | `depth_scale` | – | 1 |
| 12 | `solar_attenuation_m_1` | 1/m | 0.45 |
| 13 | `heat_capacity_j_kg_k` | J/(kg·K) | 4186 |
| 14 | `evaporation_a` | W/(m²·Pa) | 0.06901 |
| 15 | `evaporation_b` | W/(m²·Pa·(m/s)²) | 0.003450 |
| 16 | `drag_coefficient` | – | 0.0013 |
| 17 | `area_scale` | – | 1 |

Parameters are validated: the coefficients 0, 4, 6–10, 12, 14–16 must be nonnegative, the scales and
heat capacity positive, the cloud fraction in [0, 1] and the air and dew-point temperatures in
(−100, 100) °C (`thermal column parameter outside its supported physical range`).

### 4.8.2 The single-column step

The independent step (`step<T>` in `src/hydro/thermalcolumn.cpp`) reproduces one internal step of
the solver for this column in the solver's order:

1. Contact areas and volumes from the scaled depth and area; density of each layer from its
   temperature with the freshwater polynomial (clamped to −2…100 °C).
2. At each interior interface, the buoyancy \f$N^2 = (g/\rho_0)(\rho_k - \rho_{k-1})/\Delta z\f$ and
   shear squared, and from them the Richardson-damped viscosity and diffusivity
   (`ColumnPhysics::richardson`, the same function the solver uses).
3. Three implicit tridiagonal solves: temperature with \f$K_z\f$, and \f$u\f$ and \f$v\f$ with the
   viscosity, the wind stress \f$\vec{\tau}/\rho_0\f$ entering the surface layer as
   \f$\Delta t\,\tau A_0/(\rho_0 V_0)\f$.
4. Removal of the layer-mean velocity.
5. The surface flux at the new surface temperature and the heating march with attenuation parameter
   12, deposited as in Section 4.4.1 with the bed absorbing what reaches it.

When the trace is constructed it runs the solver over the whole duration, then applies this step to
each saved state and requires the largest difference from the solver's next state to be at most
2 × 10⁻¹⁰ (`native thermal-column forward qualification failed` otherwise). `evaluate` always runs
the real solver, so a perturbed run crosses mixing branches exactly as the solver would.
`maximumForwardDifference` reports the qualification margin and `minimumBuoyancyMargin` the smallest
\f$\vert N^2\vert\f$ met, a measure of how close the run came to the branch between stable and
convective mixing.

The step also records where it is not smooth: a cloud fraction at its clamp, a zero wind with a
linear wind function, a temperature at the density clamp, \f$\vert N^2\vert < 10^{-11}\f$, or shear at
its 10⁻¹² floor. Any of these sets `derivativeSupported` false; forward evaluation still works, and
derivatives are refused (@ref fvq_quality_ref_ch10_derivatives "Section 10.6").

The same experiment is available from C as `fvq_column_create` (JSON keys `layers`, `depth_m`,
`surface_area_m2`, `bed_area_fraction`, `dt_s`, `duration_s`, `checkpoint_stride`, `initial`,
`parameters`, `weather_constants`) and from Python as `fvqual.ThermalColumn`.

## 4.9 Assumptions and limitations

- **No sediment heat exchange.** The bed is adiabatic except for absorbing the shortwave that reaches
  it into the bed layer; there is no sediment temperature, conduction or hyporheic exchange.
- **No ice and no evaporative water loss.**
- **Constant \f$\rho_0 c_p\f$.** Heat capacity uses the reference density and a constant specific heat.
- **Explicit surface flux, applied after diffusion** (Section 4.3); its monotonicity bound is in
  @ref fvq_quality_ref_ch2_surface_heat "Section 2.7".
- **Sources without `temperature_c` enter at 10 °C.**
- **The thermal column** is a single closed column with equal layers and a linear taper; it does not
  represent horizontal exchange.

## 4.10 Verification

| Test | What it shows |
| --- | --- |
| `HeatBudgetSolver.EnergyEnteringTheWaterMatchesTheFlux` (`tests/test_heatbudget.cpp`) | In a 6 m, six-layer column under 500 W/m², the heat gained over 600 s equals the flux times time within 1 % (the surface temperature drifts) |
| `HeatBudgetSolver.SunlightHeatsTheColumnAndNotJustTheSkin` | Penetrating shortwave warms every layer above the bed, monotonically less with depth, the surface by more than twice the deepest interior layer |
| `HeatBudgetSolver.AShallowColumnDriftsToTheEquilibriumTemperature` | The assembled step reaches the equilibrium temperature of Chapter 2 |
| `ReservoirOperations.PrescribedHeatHasAnIndependentEnergyOracle` (`tests/test_operations.cpp`) | The prescribed path: 10⁵ J booked and added, residual below 10⁻³ J |
| `Hypsography.VerticalDiffusionUsesInterfaceAreaAndUnequalCellVolumes` (`tests/test_hypsography.cpp`) | The interface-area conductance and the audit's ±192 °C·m³ transfer to 10⁻⁹, heat and tracer residuals to 10⁻⁹, and audit replay after checkpoint restore |
| `Hypsography.SurfaceAndPenetratingSolarEnergyUseActualSurfaceAreaAndStorage` | Prescribed and meteorological heat on a tapered column use the 100 m² wet surface, not the 5,000 m² polygon; the audit closes cell by cell |
| `FVQualComponent.TemperatureIsConservedInAClosedBasinWithNoForcing` (`tests/test_fvqualcomponent.cpp`) | A closed, unforced basin keeps its heat |
| `ThermalColumn.NativeHeatShearAndGeometryDirectionalSweep` (`tests/test_thermalcolumn.cpp`) | For six layers over 300 s the replica differs from the solver by less than 10⁻¹¹ |
| `ThermalColumn.FullyMixedHeatHasIndependentDepthCapacityAndEnergyDerivatives` | One tapered layer (volume 240 m³) under 200 W/m² for 100 s reaches \f$10 + 2\times 10^{6}/(\rho_0 c_p \cdot 240)\f$ °C to 2 × 10⁻¹³ |
| `ThermalColumn.UniformDensityBranchRefusesGradientsButPermitsForwardEnsembles` | A uniform-density start marks the run unsupported for derivatives and still evaluates |
| `verification/degray/heat_transport_review.py`, `verification/degray/test_heat_transport_review.py` | Independent closure of the saved DeGray cell heat ledgers and the attribution of heat content by process |

The field evaluation is @ref fvq_application_ch4_degray.

## 4.11 Source map

| Step | File | Function |
| --- | --- | --- |
| Heat order within the step | `src/hydro/internalmode.cpp` | `InternalModeSolver::step` |
| Transport of temperature | `src/hydro/internalmode.cpp` | `InternalModeSolver::transportScalars` |
| Surface and penetrating heat, prescribed flux, bed absorption, ledger | `src/hydro/internalmode.cpp` | `InternalModeSolver::applySurfaceHeatFlux` |
| Ledger and audit structures | `include/fvqual/hydro/processbudget.h` | `ProcessBudget`, `HeatTransportAudit` |
| Heat residual | `src/hydro/internalmode.cpp` | `InternalModeSolver::scalarBudgetResidual` |
| Controlled column | `src/hydro/thermalcolumn.cpp` | `ThermalColumnTrace::evaluate`, `ThermalColumnTrace::defaultParameters`, `ThermalColumnTrace::defaultInitial` |
| Shared column physics | `include/fvqual/hydro/columnphysics.h` | `ColumnPhysics::richardson`, `ColumnPhysics::exchange`, `ColumnPhysics::surface`, `ColumnPhysics::freshwaterDensity` |
| C entry points | `src/capi/capi_column.cpp` | `fvq_column_create` |
