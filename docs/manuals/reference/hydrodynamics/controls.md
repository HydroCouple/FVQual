@page fvq_controls Tributaries, selective withdrawal and hydraulic controls

## Placing and withdrawing water

For a prescribed water rate Q and vertical weights wₖ with sum one, layer k receives wₖ Q. For inflow, multiply each layer rate by the supplied concentration. For withdrawal, use the concentration of the water actually removed. Opposing gross flows can make the net volume rate zero even as a tracer is replaced. Track gross loads before summing the water equation.

Uniform placement weights by layer thickness. Surface and bed placement select a single layer. Elevation placement selects the nearest centre. The temperature-based density-matched source scans from the surface for the first ambient layer at least as dense as the inflow and otherwise reaches the bottom. This is a placement approximation and has no resolved near-field plume entrainment.

## Selective withdrawal lineage and variant

Bohan and Grace (1973) and Smith et al. (1987) studied stratified withdrawals. Zhang and Berger's W2 v5 technical note restates the zone relations. The FVQual attribution record documents consultation of W2's downstream withdrawal routine to choose between the classic outward layer march and a later proposed search. FVQual implements the classic march. This distinction matters when an outlet is close to a thermocline. @ref fvq_withdrawal_sources.

For candidate separation H from the port, compute N(H) = √(g |ρₖ − ρₚ| / (Hρₚ)), in s⁻¹. For outlet magnitude Q in m³/s, local trial thickness d = (c Q/N)^(1/3) for a point sink and d = √(2c Q/(W N)) for a line sink of width W. FVQual uses c = 2 in the outer tenths of water depth near the bed or surface and c = 1 elsewhere. March upward and downward from the port layer until the separation reaches the trial thickness or a boundary terminates the zone. The parser accepts a positive `withdrawal_angle_rad`. The current thickness calculation shown here uses Q, W, N and c; changing only that angle does not select a different zone law. Density contrast and N are reevaluated at each candidate. A uniform density profile provides no stratification bound on this expression; the available water column bounds the zone.

Layer weights inside the zone determine the withdrawn temperature and mass. For a freely developing asymmetric zone the fastest approach layer can be displaced from the port. The point-sink report, W2 technical note and implemented branches are separately identified in @ref fvq_withdrawal_sources. The local Froude-condition and asymmetric-zone tests exercise those branches. [Implementation](../../../../src/forcing/sources.cpp) · [Verification](../../../../tests/test_sources.cpp)

## Rating structures and targeting a release

| Control | Implemented water-rate magnitude |
|---|---|
| Weir | For upstream head H above crest, free discharge is C W H^(3/2). For positive tailwater head h below H, multiply by [1 − (h/H)^(3/2)]^0.385. Equal or higher downstream head suppresses release |
| Orifice | C A f √(2g ΔH), where opening fraction f is bounded by zero and one. Use head on the centre for free discharge and upstream minus tailwater elevation when submerged |
| Full pipe | The same area/opening law with positive head difference above the larger of crest and downstream elevation |
| Pump | Capacity magnitude sets the available rate. Direction, control levels and scheduled demand govern actual delivery |

Coefficient dimensions differ between weir and orifice laws. Record the rating basis and datum before transferring a calibrated coefficient between sites. For group demand D and two ports that bracket a requested temperature T, the warm fraction is (T − Tcold)/(Twarm − Tcold). With 10 °C and 20 °C ports and a 14 °C target, the ideal fractions are 0.6 cold and 0.4 warm. FVQual clips releases to available capacities. With an unreachable target it can select the nearest port. Inspect delivered release and resulting mixture; a requested target alone cannot establish compliance. [Rating equations](../../../../src/forcing/structures.cpp) · [Group allocation](../../../../src/forcing/outletgroups.cpp)
