@page fvq_technical FVQual Technical Formulations Manual

The reference is organized by physical process. Each volume explains state variables and units, governing balances, discrete approximations, and the experiment that tests the implementation. Equations use SI unless a constituent's registry entry specifies another concentration unit.

- @subpage fvq_hydraulics — storage and moving coordinates, shallow-water fluxes, boundary characteristics, internal pressure, mixing and hydraulic controls.
- @subpage fvq_quality — surface energy, radiation, conservative scalar transport, reaction kinetics and sediment exchange.
- @subpage fvq_verification — analytical verification, benchmark reproduction and field evidence.
- @subpage fvq_symbols — notation, dimensions and sign conventions shared by both volumes.
- @subpage fvq_lineage — primary literature, model/document versions, adapted source code and executable evidence.

To construct the corresponding input, see @ref fvq_user. To choose an experiment for a management question, see @ref fvq_application. The capability record in @ref fvq_status identifies the supported execution and sensitivity configurations.
