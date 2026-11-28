@page fvq_energy Surface energy exchange, optical penetration and wind stress

## Energy pathways

Heat inventory in a cell is E = ρ₀ cₚ V T with 0 °C as reference. The operations and coupling examples use ρ₀ = 1,000 kg/m³ and cₚ = 4,186 J/(kg·K). A 100 W/m² net input over 200 m² for 60 s adds 1.2 MJ before other terms. A perfectly mixed 1,000 m³ volume would warm by about 0.000287 °C. Surface temperature in a stratified basin responds to the portion retained in its surface layer.

FVQual uses a bulk surface balance. Flux densities are in W/m², positive into the water. Let S be incident shortwave, a albedo, β the fraction absorbed immediately at the surface, and c cloud fraction. Temperatures with subscript K are absolute temperatures in kelvin. The formulas below are the implemented bulk coefficients, whose calibration can depend on site, measurement height and exposure.

| Term | Implemented relation and interpretation |
|---|---|
| Shortwave | Net solar = (1 − a)S. Surface absorption is β times net solar. The fraction 1 − β enters the optical column |
| Atmospheric longwave | Net downward term = (1 − reflected fraction) × (0.937 × 10⁻⁵ Tair,K²) × σ Tair,K⁴ × (1 + 0.17c²). Cloud fraction is limited to [0,1] |
| Water back radiation | −εwater σ Twater,K⁴. The Stefan–Boltzmann coefficient used in the kernel is 5.670374419 × 10⁻⁸ W/(m²·K⁴) |
| Latent | −F(U) [es(Twater) − es(Tdew)], with es(T) = 610.78 exp[17.27T/(T + 237.3)] Pa for Celsius T. Dry air usually produces heat loss |
| Sensible | −F(U) γ (Twater − Tair), where γ is the pressure-adjusted psychrometric coefficient in Pa/K |
| Wind stress | Magnitude ρair Cd U² and components along cosine/sine of the toward-angle from +x. Momentum forcing can move warm water independently of the surface energy input |

The evaporation wind function is F(U) = aₑ + bₑ Uⁿ. The bulk code adjusts wind between its measured and evaporation reference heights using a logarithmic roughness profile when the heights differ. Momentum stress uses its wind input directly. The default surface fraction is 0.45, albedo 0.06 and water emissivity 0.97. Check coefficient units before importing W2 wind functions, especially the difference between Pa and millibars in vapor-pressure deficits. The operations latent term changes energy without removing water from storage. [Bulk equations](../../../../include/fvqual/hydro/columnphysics.h) · [Coefficient definitions](../../../../include/fvqual/hydro/heatbudget.h)

## Light inside a water cell

For attenuation K in m⁻¹ and thickness h in m, define optical depth τ = Kh. Downward irradiance through a homogeneous layer changes from Iin to Iout = Iin exp(−τ). The layer mean is Iin(1 − exp(−τ))/τ, approaching Iin as τ goes to zero. Use the layer mean to drive a light-dependent reaction. Absorbed **power** in a tapered cell depends on Iin Atop − Iout Abottom. Comparing only irradiance at two interfaces omits the intercepted bank area. FVQual's heat treatment immediately absorbs intercepted radiation according to its bed policy.

The kinetics light field can add specific attenuation from declared constituents. For example, 0.02 m²/g times 5 g/m³ adds 0.10 m⁻¹ to attenuation. Keep those optical concentrations and the species units consistent. For a 1 m layer with total K = 0.5 m⁻¹, roughly 60.65% of the entering beam exits the lower face and mean irradiance is roughly 78.69% of its entering value. These are optical fractions; they precede any conversion to temperature. [Light evaluator](../../../../src/kinetics/lightfield.cpp) · [Light verification](../../../../tests/test_lightfield.cpp)

**Lineage and validation.** The W2 manuals describe the reservoir heat and radiation lineage, while FVQual documents its own coefficient choices and finite-volume heat deposition. The heat tests compare vapor pressure, surface/exiting solar flux, equilibrium and water-column energy. The DeGray field comparison tests the combined effect of heat forcing and circulation. See @ref fvq_field_sources and @ref fvq_field. [Heat-budget tests](../../../../tests/test_heatbudget.cpp)
