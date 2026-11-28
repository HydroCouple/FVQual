@page fvq_concept Conceptual model and study design

## Draw the control volume first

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

## Choose the spatial representation

A generated rectangular basin is a good place to check units, kinetics and budget signs. An imported tri-quad basin is appropriate when tributaries, lateral gradients or outlet position matter. A longitudinal chain derived from W2 segment widths can preserve the storage curve and vertical thermal structure while carrying little independent information about cross-basin flow. Inspect the storage-stage curve and the representativeness of each observation before using any of these representations to answer a site question.

## Choose the clock

The workflow requests outputs on the coupling interval. Each request can contain several internal steps, each internal step can contain many external gravity-wave steps, and a reaction integrator can subdivide a cell's reaction interval again. A scheduled control can change between reports. Comparing an input knot with the nearest output row can give a false timing error. Integrate the forcing over the intervening interval before comparing amounts. External data using civil times also need the event epoch, time zone and an explicit convention for timestamps at interval ends.

## Minimum evidence for an application

For a release study, compare initial and final storage with all gross transfers. For thermal stratification, compare observed profiles at their actual times and depths and inspect signed heat inputs. For chemistry, compare loaded mass, final inventory and process changes on one mass basis. Choose the independent observable before fitting parameters. Worked examples begin in @ref fvq_application.
