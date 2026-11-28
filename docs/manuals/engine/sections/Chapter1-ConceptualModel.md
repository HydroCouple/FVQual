@page fvq_engine_ch1_conceptual_model CHAPTER 1 - The Conceptual Model

@tableofcontents

## 1.1 Conceptual model and study design

### Draw the control volume first

Define the shoreline and bed that enclose the receiving water. Mark each tributary, pump, release, open edge and network outfall once. Assign its owner: a prescribed reservoir source, an open boundary, a hydraulic structure, or a coupled donor. A network loading and a tributary representing the same discharge would count the volume twice. An internal transfer has an intake and delivery point inside the same model.

| Object | Position or dimensions | What the model stores or exchanges |
|---|---|---|
| Horizontal node and face | Node coordinates and bed elevation, ordered triangle or quad | Faces carry stage and identify columns. Node pairs identify exterior edges |
| Water cell | One column and one surface-to-bed layer | Water volume, horizontal velocity, temperature and registered constituent values |
| Layer interface | Actual elevation at the current time | Wet area and vertical exchange between adjacent cells |
| Atmospheric field | Uniform over the basin or one value per column | Incoming energy and wind stress |
| Source or structure | A column, elevation or vertical placement rule | Signed water rate, applied inflow concentrations, ambient withdrawal |
| Benthic store | At the bed of a column | Areal stock, which must be multiplied by bed-store reference area for a mass balance |
| Observation | Location, clock time, vertical reference and measured unit | A measurement that has to be mapped onto the moving model state |

### Choose the spatial representation

A generated rectangular basin is a good place to check units, kinetics and budget signs. An imported tri-quad basin is appropriate when tributaries, lateral gradients or outlet position matter. A longitudinal chain derived from W2 segment widths can preserve the storage curve and vertical thermal structure while carrying little independent information about cross-basin flow. Inspect the storage-stage curve and the representativeness of each observation before using any of these representations to answer a site question.

### Choose the clock

The workflow requests outputs on the coupling interval. Each request can contain several internal steps, each internal step can contain many external gravity-wave steps, and a reaction integrator can subdivide a cell's reaction interval again. A scheduled control can change between reports. Comparing an input knot with the nearest output row can give a false timing error. Integrate the forcing over the intervening interval before comparing amounts. External data using civil times also need the event epoch, time zone and an explicit convention for timestamps at interval ends.

### Minimum evidence for an application

For a release study, compare initial and final storage with all gross transfers. For thermal stratification, compare observed profiles at their actual times and depths and inspect signed heat inputs. For chemistry, compare loaded mass, final inventory and process changes on one mass basis. Choose the independent observable before fitting parameters. Worked examples begin in @ref fvq_application_manual.

## 1.2 Prepare the domain and initial state {#fvq_geometry}

- @ref fvq_meshtext — write a SWMM-2D or SMS file, select units and interpret source IDs.
- @ref fvq_meshpackage — inspect the JSON fields, NetCDF layout, faces, edges and vertical cell indices.
- @ref fvq_meshcase — import a complete mesh, run a boundary inflow and check storage and tracer mass by hand.

### From survey or mesh to water columns

Bring a horizontal mesh of the receiving waterbody, elevations in a known vertical datum, an initial water level in that datum, and initial temperature or constituent profiles. Identify tributaries, open edges, control structures and observation sites in the same coordinate system before assigning them to cells. FVQual's example starts with an existing mesh. Watershed delineation and runoff generation belong upstream of this reservoir calculation.

The [example input](../../../../examples/swmm_reservoir/reservoir.2dm) represents a 20 m × 10 m basin with a flat bed at −5 m. Run the import once per new output package. Keep the generated JSON and its NetCDF companion together.

~~~sh
build/apps/fvqual import-mesh examples/swmm_reservoir/reservoir.2dm \
  examples/swmm_reservoir/reservoir.mesh.json \
  --crs LOCAL --datum synthetic-bed --elevation-kind bed-elevation
build/apps/fvqual inspect-mesh examples/swmm_reservoir/reservoir.mesh.json
build/apps/fvqual mesh examples/swmm_reservoir/reservoir.mesh.nc --layers 3 --surface 0
~~~

Use `LOCAL` only when local coordinates are intentional. For survey data, supply the projected CRS, datum and source units. The importer distinguishes `bed-elevation` and `terrain-elevation`. An urban terrain surface can locate an outfall while still giving the wrong submerged storage. If a package already exists, inspect and reuse it or import to a new name and update the composition URI.

The fixture's inspection should report six nodes, three faces, two triangles, one quad, six exterior edges, a single boundary loop and 200 m² of plan area. Check domain count, loops and areas against the waterbody outline. A hole can represent an island. The report's `geometry_valid` concerns topology and geometry. Establish reservoir suitability by checking depth, storage versus stage, connected wet columns and resolution against independent information.

@image html fvq_domain.svg "Mixed-cell reservoir and its initial layered section. The edge, inlet and pump correspond to the scheduled operations example." width=820px

### Place the initial state

For @ref fvq_application_ch1_operating_rules, the mesh URI supplies the horizontal geometry and `geometry_counts` requests three layers. Initial surface elevation is 0 m in this case. Supply `initial_temperature_c` as a uniform value, a surface-to-bed layer profile, or face-major cell values. Here `[22, 16, 12]` assigns the same stratified profile to every column. With the example's constant plan area, the initial volume is 200 m² × 5 m = 1,000 m³.

Column, node and cell indices serve different purposes. A source identifies a horizontal column. An open boundary identifies an exterior edge by its two endpoint node indices. A layered output identifies a cell by `column * layer_count + layer`, with layer zero at the surface. Keep the mesh's face order with every forcing mapping and result. For a field profile sampled at fixed elevation, use the saved interface elevations at that output time. A fixed layer index follows the changing surface.

## 1.3 Physical Objects and Their Representation {#fvq_engine_ch1_objects}

FVQual represents a reservoir as a horizontal finite-volume mesh extruded into terrain-following
layers. Every other object is placed on that mesh.

| Object | Represented as | Input (Chapter 2) |
| --- | --- | --- |
| Horizontal mesh | Nodes with plan coordinates; faces that are triangles or quadrilaterals (mixed meshes are allowed); one bed elevation per face. Each face is a water column. | `mesh`, or a generated rectangular basin from `geometry_counts`/`geometry_values` (@ref fvq_engine_ch2_meshes "Section 2.3") |
| Layers | `layer_count` terrain-following (sigma) layers per column, uniform or at the normalized interfaces `sigma_interfaces`; the layers stretch and compress with the free surface | `layer_count`, `sigma_interfaces` |
| Cells | One column × one layer; cell `column * layer_count + layer`, layer 0 at the surface | — |
| Open boundary | An exterior edge, identified by its two endpoint node indices, with a prescribed flux or condition | `open_boundaries` (@ref fvq_engine_ch2_forcing "Section 2.4") |
| Source | A column with a signed water rate (inflow positive, withdrawal negative), inflow temperature and concentrations, and a vertical placement rule | `sources` (@ref fvq_engine_ch2_operations "Section 2.5") |
| Structure and outlet group | Withdrawal works that rate themselves against the water level; an outlet group splits a scheduled release between its ports | `structures`, `outlet_groups` |
| Internal transfer | A paired intake and delivery between columns, applied together so it cannot create or destroy water | `internal_transfers` |
| Coupled inflow | Water, heat and species already debited by a donor model, placed in a column for one interval | `recorded_inflows`, `integrated_inflows` (@ref fvq_engine_ch2_inflows "Section 2.7") |
| Species | Temperature (reserved, °C), water age (reserved, days), and transported constituents (pollutants, normally kg/m³), including reaction species and settling particulates | `conservative_species`, `reaction_deck`, `kinetics_file` (@ref fvq_engine_ch2_reaction_deck "Section 2.6") |
| Atmosphere | Air temperature, wind and radiation, uniform or one value per column | `meteorology`, `met_air_temperature`, the `air_temperature` input |

The vertical placement of a source or coupled inflow is one of: spread uniformly over the column,
at the surface layer, at the bed layer, at a given elevation, or into the layer whose density matches
the inflow's (density-matched placement).

## 1.4 State Variables and Conserved Quantities {#fvq_engine_ch1_state}

| Variable | Where | Units | Meaning |
| --- | --- | --- | --- |
| `eta` | Column | m | Free-surface elevation |
| `ubar`, `vbar` | Column | m/s | Depth-averaged velocity of the external (barotropic) mode |
| `u`, `v` | Cell | m/s | Horizontal velocity along the mesh reference axes |
| `density` | Cell | kg/m³ | Water density from the equation of state |
| species | Cell | species units | Temperature, age and constituent values, stored species-major over cells |

The state store also reserves interface arrays `w`, `kz` and `km` (vertical velocity, eddy
diffusivity and eddy viscosity), but the solver keeps the vertical fluxes and eddy coefficients in
its own working arrays and does not write them there (`include/fvqual/state/statestore.h`).

Three quantities are conserved and accounted: water volume (m³), heat relative to 0 °C
(\f$ \rho c_p V T \f$, J) and the mass of each constituent (concentration × volume, kg). Every
change to them passes through a named budget term: sources, structures, open boundaries, coupled
inflows and internal transfers in and out, and for heat and constituents the surface exchange,
settling and reaction terms. The run reports each term and the residual between the initial
inventory plus the net terms and the final inventory (@ref fvq_engine_ch4_reports "Chapter 4").

## 1.5 Time and the Order of Operations {#fvq_engine_ch1_clocks}

FVQual nests four clocks:

| Clock | Set by | Role |
| --- | --- | --- |
| Run | `duration_s` (and `epoch_julian_day` for calendar time) | The simulated period |
| Coupling interval | `coupling_interval_s` | One workflow update: inputs read, coupled transfers applied, outputs published |
| Internal step | Adaptive, at the Courant limit of the internal mode, bounded by `maximum_time_step_s` | One three-dimensional step; a scheduled operation change also ends a step |
| External substep | Adaptive, many per internal step | The free surface and depth-averaged velocity (gravity waves) |

Reactions may subdivide a cell's reaction interval again with their own adaptive integrator. Within
one internal step the solver works in this order (`InternalModeSolver::step`,
`src/hydro/internalmode.cpp`):

1. Apply operation controls; update density; rate and place the forcing: internal transfers, outlet
   groups, structures, then source inflows and withdrawals against the current density field.
2. Compute the surface wind stress used by both modes.
3. Update density, then the vertical mixing it controls, then the baroclinic pressure.
4. Record the layer geometry before the surface moves.
5. Run the external mode's substeps with its share of the baroclinic forcing, re-rating
   head-dependent structures and resolving open boundaries as the level changes.
6. Advance the internal momentum on the old geometry.
7. Rebuild the layer geometry from the new free surface, reconcile the two modes and build fluxes
   consistent with both.
8. Transport the scalars (temperature, age, constituents) on those fluxes; settle particulates.
9. Apply reactions to the transported field (first-order operator splitting).

The equations of each stage are in the @ref fvq_hydrodynamics_reference_manual "Hydrodynamics" and
@ref fvq_quality_reference_manual "Water Quality" reference manuals.

## 1.6 Units, Coordinates and Sign Conventions {#fvq_engine_ch1_units}

- Units are SI throughout: meters, seconds, kilograms, cubic meters, joules, watts and degrees
  Celsius. There is no unit-system option.
- Elevations are positive upward in the mesh's declared vertical datum; bed elevations belong to
  faces.
- Internally the normalized vertical coordinate runs from 0 at the surface to 1 at the bed; the
  layered NetCDF output uses the CF convention, 0 at the surface to −1 at the bed.
- Velocities are components along the mesh's reference axes.
- Heat is counted relative to 0 °C; a transfer's heat is \f$ \rho c_p V T \f$ for the transferred
  volume and temperature, not an extra heat source.
- Source and transfer water rates are signed: positive into the reservoir, negative out.
- Operations schedules and output times are elapsed seconds from the start of the run; calendar time
  is the epoch (a Julian day) plus elapsed time.

## 1.7 Scope and Limitations {#fvq_engine_ch1_scope}

FVQual identifies as an alpha engine (@ref fvq_status). Its hydrodynamics are hydrostatic and
Boussinesq, on terrain-following layers; the Coriolis parameter is uniform (zero by default). The
three-dimensional mode has no wetting and drying: initialization refuses a dry column with
`column <c> is dry; the internal mode requires every column to be wet (three-dimensional wetting
and drying is deferred to F3.4)` (`FVQ_ERR_DRY_COLUMN` through the C API), so the domain must
exclude ground that is dry at the start or would dry during the period. Coupling with
SWMM is one way: the reservoir receives water, heat and mass from the network but does not return a
receiving-water stage, and flow reversal is not represented. The qualified derivative paths hold
hydraulics fixed except in the controlled thermal-column experiment
(@ref fvq_engine_ch5_derivatives "Section 5.6"). Field predictive performance has been examined at
DeGray Lake (@ref fvq_application_ch4_degray) and must be established anew for another site.
