@page fvq_hydro_ref_ch6_equation_of_state Chapter 6: Equation of State

@tableofcontents

\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_

Density is what makes a reservoir model three-dimensional in any interesting sense. It sets the
stratification that suppresses vertical mixing, steers an inflow to the depth where it matches, and
drives the baroclinic circulation. A density error of a fraction of a kilogram per cubic metre can
decide whether a column stratifies. This chapter gives the equation of state FVQual evaluates, where
and when the solver evaluates it, and every place the result enters the hydrodynamics.

## 6.1 Scope

`Hydro::EquationOfState` computes the density of water at one atmosphere from temperature,
salinity (or total dissolved solids) and suspended solids. There is no pressure (compressibility)
term: at reservoir depths the in-situ compression changes density by about 0.05 kg/m³ per 10 m, a
uniform increase with depth that the Boussinesq anomaly form does not need. The temperature
dependence is what matters most in fresh water, because of the density maximum near 4 °C.

## 6.2 Freshwater density {#fvq_hydro_ch6_freshwater}

With \f$T\f$ the water temperature (°C), clamped to the interval \f$[-2, 100]\f$ °C before evaluation:

| | | | |
|---|---|---|---|
| \f[\rho_w(T) = 999.842594 + 6.793952\times10^{-2}\, T - 9.095290\times10^{-3}\, T^2 + 1.001685\times10^{-4}\, T^3 - 1.120083\times10^{-6}\, T^4 + 6.536332\times10^{-9}\, T^5\f] | Pure water at one atmosphere (kg/m³) | (6-1) | |

This is the pure-water polynomial of the UNESCO one-atmosphere equation of state (Fofonoff and
Millard, 1983). Evaluated values:

| \f$T\f$ (°C) | 0 | 4 | 10 | 15 | 20 | 25 | 30 |
|---|---|---|---|---|---|---|---|
| \f$\rho_w\f$ (kg/m³) | 999.8426 | 999.9750 | 999.7021 | 999.1016 | 998.2063 | 997.0480 | 995.6511 |
| \f$d\rho_w/dT\f$ (kg/m³/°C) | +0.068 | −0.000 | −0.088 | −0.151 | −0.206 | −0.256 | −0.302 |

The maximum is 999.9750 kg/m³ at 3.98 °C. The sensitivity grows with temperature, so a 1 °C
contrast at 25 °C stratifies about three times more strongly than the same contrast at 10 °C, and
water below 4 °C is lighter as it cools, which produces winter inverse stratification. A linear
equation of state cannot represent either effect.

**Clamping.** Outside \f$[-2, 100]\f$ °C the polynomial is evaluated at the nearer bound, so density
is constant there and its derivative is zero. The derivative-carrying thermal column refuses
derivatives when a temperature reaches the clamp (Chapter 7).

## 6.3 Dissolved and suspended solids {#fvq_hydro_ch6_solids}

With \f$S\f$ the salinity or total dissolved solids (kg/m³, numerically equal to practical salinity in
the dilute range; clamped at zero), the one-atmosphere salinity terms are added when \f$S > 0\f$:

| | | | |
|---|---|---|---|
| \f[\rho(T, S) = \rho_w(T) + A(T)\, S + B(T)\, S^{3/2} + C\, S^2\f] | Dissolved solids | (6-2) | |
| \f[A = 0.824493 - 4.0899\times10^{-3} T + 7.6438\times10^{-5} T^2 - 8.2467\times10^{-7} T^3 + 5.3875\times10^{-9} T^4\f] | | (6-3) | |
| \f[B = -5.72466\times10^{-3} + 1.0227\times10^{-4} T - 1.6546\times10^{-6} T^2, \qquad C = 4.8314\times10^{-4}\f] | | (6-4) | |

At 20 °C, \f$S = 0.5\f$ kg/m³ (500 mg/L of dissolved solids) adds 0.38 kg/m³ — as much as cooling
the water by about 2 °C — and \f$S = 35\f$ gives 1024.76 kg/m³.

Suspended solids \f$SS\f$ (kg/m³) add their excess mass over the water they displace, with a particle
density \f$\rho_p = 2650\f$ kg/m³ (quartz, `EquationOfState::kParticleDensity`):

| | | | |
|---|---|---|---|
| \f[\rho \leftarrow \rho + SS \left( 1 - \frac{\rho}{\rho_p} \right)\f] | Suspended solids | (6-5) | |

so 0.1 kg/m³ (100 mg/L) of suspended sediment adds 0.062 kg/m³ at 20 °C.

## 6.4 Where and when the solver evaluates density {#fvq_hydro_ch6_evaluation}

`InternalModeSolver::updateDensity` sets the density of every cell to

\f[
\rho_{i,k} = \rho\left( T_{i,k},\ \max(S_{i,k}, 0) \right),
\f]

with \f$T\f$ from the reserved temperature species (4 °C, the density maximum, when the model has no
temperature species) and \f$S\f$ from the species named by `InternalModeOptions::salinitySpeciesId`
(zero when the option is empty, "salinity species '…' is not registered" when it names nothing).
**The solver never passes suspended solids**: (6-5) is available to callers of
`EquationOfState::density` but no transported particulate changes the model's density. A
composition has no key for the salinity species, and the FVQual component always registers
temperature, so every composition run evaluates \f$\rho = \rho_w(T)\f$.

The density field is refreshed at initialization, at the start of each step (before the operations
are placed, and again before the mixing coefficients), and at the end of the step after transport,
settling and reactions. The mixing coefficients, the pressure gradient, the source placement and
the internal time step of a step therefore all see the density at its start; a temperature change
made by transport or reactions takes effect in the next step.

## 6.5 Where density enters the hydrodynamics

| Use | Quantity | Chapter |
|---|---|---|
| Baroclinic pressure gradient | anomaly \f$\rho - \rho_0\f$ in (5-1) and its in-layer slope (5-2) | 5 |
| Vertical mixing | \f$N^2 = (g/\rho_0)(\rho_k - \rho_{k-1})/\bar{\Delta z}\f$ at every interior interface | 7 |
| Internal time step | domain-wide contrast \f$g' = g(\rho_{\max} - \rho_{\min})/\rho_0\f$ | 5 |
| Density-matched inflow placement | inflow density \f$\rho_w(T_{\mathrm{in}})\f$ against the ambient column | 10 |
| Selective withdrawal | contrast between each candidate layer and the outlet layer; parabolic draw in density | 10 |
| Outlet-group blending | withdrawal envelope used to probe each port's delivered temperature | 10 |
| Two-equation closure | \f$N^2\f$ in the buoyancy production and the stability functions | 7 |

The reference density \f$\rho_0\f$ (1000 kg/m³) is a constant of the Boussinesq approximation, not
the density at any temperature; typical anomalies are −0.3 to −4.3 kg/m³ between 10 °C and 30 °C.
Only gradients and contrasts of \f$\rho\f$ enter the dynamics, so the choice of \f$\rho_0\f$ affects
the results only through the \f$1/\rho_0\f$ factors and the Boussinesq residual of (2-7).

**Example.** A 10 m thermocline from 20 °C to 10 °C has
\f$\Delta\rho = 999.7021 - 998.2063 = 1.4958\f$ kg/m³, so
\f$N^2 = 9.80665 \times 1.4958 / (1000 \times 10) = 1.47\times10^{-3}\f$ s⁻² and
\f$N = 0.038\f$ s⁻¹ (a buoyancy period of 2.7 minutes).

## 6.6 Assumptions and limitations

- One-atmosphere density: no compressibility.
- Salinity is used only through `salinitySpeciesId` (composition key `salinity_species`; not in
  the C API), a transported species read in kg/m³.
- Density-matched placement computes the inflow density from its temperature alone,
  \f$\rho_w(T_{\mathrm{in}})\f$, even when the ambient density includes salinity.
- Suspended solids never change the model's density.
- Temperatures outside \f$[-2, 100]\f$ °C are clamped.

## 6.7 Verification

| Test | What it shows |
|---|---|
| `EquationOfState.MatchesReferenceFreshwaterDensities` | 999.84, 999.97, 999.70, 998.21 and 995.65 kg/m³ at 0, 4, 10, 20 and 30 °C, within 0.01 kg/m³ |
| `EquationOfState.ReproducesTheDensityMaximumNearFourDegrees` | The maximum lies within 0.3 °C of 4 °C |
| `EquationOfState.DensityFallsMonotonicallyAboveTheMaximum` | Density decreases with temperature above the maximum |
| `EquationOfState.SalinityAndSolidsIncreaseDensity` | (6-2) increases density with salinity and gives 1024.8 ± 0.5 kg/m³ at 20 °C and \f$S = 35\f$; (6-5) adds less than 1 kg/m³ for 1 kg/m³ of solids |
| `EquationOfState.StratificationContrastIsPhysicallySized` | A 25 °C epilimnion over a 5 °C hypolimnion differs by 2 to 4 kg/m³ |
| `InternalMode.SalinityDrivesALockExchange` | With `salinitySpeciesId` set, density is \f$\rho(T, S)\f$ in every cell, and salt alone at a uniform 10 °C drives a lock-exchange front at 0.23 m/s against 0.31 m/s from \f$0.5\sqrt{g'H}\f$ (within the thermal test's 35 %), conserving salt |
| `InternalMode.StratifiedBasinOnAFlatBedStaysAtRest` | A density-stratified basin at rest stays at rest and keeps its stratification |

## 6.8 Source map

| Item | File | Function |
|---|---|---|
| Polynomial and solids | [equationofstate.cpp](../../../../../src/hydro/equationofstate.cpp) | `EquationOfState::freshwaterDensity`, `EquationOfState::density` |
| Templated polynomial (shared with the differentiable column) | [columnphysics.h](../../../../../include/fvqual/hydro/columnphysics.h) | `ColumnPhysics::freshwaterDensity` |
| Cell density | [internalmode.cpp](../../../../../src/hydro/internalmode.cpp) | `InternalModeSolver::updateDensity` |
| Interface | [equationofstate.h](../../../../../include/fvqual/hydro/equationofstate.h) | @ref FVQual::Hydro::EquationOfState |
