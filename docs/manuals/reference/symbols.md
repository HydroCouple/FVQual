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
