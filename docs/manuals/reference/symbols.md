@page fvq_symbols Symbols, signs and unit conventions

| Quantity | Meaning in these manuals | Units or convention |
|---|---|---|
| b, η, z, H | Bed elevation, surface elevation, physical elevation, water depth | m. Elevations positive up, H = η − b |
| s, σ | FVQual normalized interface; CF sigma in the layered writer | Dimensionless. Internal 0 to +1 downward; CF 0 to −1 |
| A, V, L | Wet area, stored volume and edge length | m², m³, m. Distinguish plan area, wet surface area and shared interface area |
| uₙ, q, Q | Face-normal velocity, specific discharge and volume rate | m/s, m²/s, m³/s. Positive boundary input magnitude is inward. Solver-oriented edge flux uses the edge normal |
| ρ₀, ρ, cₚ | Reference and actual density, heat capacity | kg/m³ and J/(kg·K). Heat inventory uses temperature relative to 0 °C |
| N², S², Ri | Squared buoyancy frequency, squared shear and gradient Richardson number | s⁻², s⁻² and dimensionless |
| ν, K, Kₕ, w | Momentum viscosity, vertical scalar diffusivity, horizontal scalar diffusivity and species settling speed | m²/s for exchange coefficients; m/s downward for settling |
| C, M, J | Concentration, amount and areal process flux | e.g. kg/m³, kg and kg/(m²·s). A benthic concentration has amount per area |
| Δt, k | Integration interval and a first-order rate constant | s and s⁻¹. Divide a per-day rate by 86,400 before using it in a per-second law |
| RMSE, bias | Root mean square and mean signed model-minus-observed error | Same units as the quantity assessed. Support and sample count belong with the metric |

HLLC means Harten–Lax–van Leer–Contact. MUSCL is a reconstruction scheme for conservation laws. FCT means flux-corrected transport. CFL denotes the Courant–Friedrichs–Lewy stability condition. JVP and VJP are Jacobian-vector and vector-Jacobian products. CF and UGRID are metadata conventions for scientific arrays and unstructured grids. Follow @ref fvq_lineage for references and @ref fvq_files to match these quantities to recorded items.

## Notation in the reference volumes

Each reference chapter defines its symbols at first use. The water quality volume's shared notation
is in @ref fvq_quality_ref_ch1_overview (Section 1.6). The hydrodynamics volume uses:

| Symbols | Meaning | Units |
|---|---|---|
| b, η, H = η − b | Bed elevation, surface elevation, depth | m |
| s, s_k, K | Normalized depth (0 surface, 1 bed), sigma interfaces, layer count | –, –, – |
| θ, b_σ, Δz_min | Stretching intensity, stretching blend, minimum layer thickness | –, –, m |
| z_{i,k}, Δz | Interface elevation (k = 0 surface, k = K bed), layer thickness | m |
| χ_{i,e}, d_e, δ_e | Edge orientation sign, centroid distance, normal distance | ±1, m, m |
| A^I, A(z), 𝒱(η) | Interface area, storage-curve area, stored volume | m², m², m³ |
| S_L, S_R, S_⋆, h_⋆ | Riemann signal and contact speeds, star depth | m/s, m/s, m |
| Cr^e, Cr | External and internal Courant numbers | – |
| D, h_f, h_c | Friction rate, friction depth, conveyance depth | 1/s, m, m |
| Q^col, Φ_e | Column source, edge volume flux | m³/s |
| ρ′, a_bc, C_b | Density anomaly, baroclinic acceleration, bed drag coefficient | kg/m³, m/s², – |
| q_{e,k}, Q_e, ω | Layer flux, external transport, vertical volume flux per plan area | m³/s, m³/s, m/s |
| ν_t, K_t, S_M, S_H | Turbulent viscosity and diffusivity, stability functions | m²/s, m²/s, – |
| u*_s, u*_b, z_0b, z_0s | Surface and bed friction velocities, roughness lengths | m/s, m |
| φ_k, z_p, d_m | Placement weights, port elevation, withdrawal zone thickness | –, m, m |

Some letters carry different meanings in different chapters; the chapter's own definition governs:
φ is latitude (quality Chapter 2), the mean attenuation factor (quality Chapter 3), the
Barth–Jespersen limiter (quality Chapter 5) and placement weights (hydrodynamics Chapter 10); θ is
the sigma stretching intensity (hydrodynamics Chapter 2), the wind direction (hydrodynamics
Chapter 11 and quality Chapter 2) and the Arrhenius temperature base (quality Chapter 9); μ is the
settling Courant number (quality Chapter 6) and a growth rate (quality Chapter 9).

