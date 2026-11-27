@page fvq_status Implementation status

The engine identifies as **0.1.0-alpha.1**. CPU simulations, operations, water quality and one-way interval coupling have executable examples. The repository describes the overall implementation as pre-alpha. Read each qualification in the context of its model, forcing and observation set.

| Area | Implemented and exercised | Remaining scope or qualification |
|---|---|---|
| Reservoir physics | Mixed tri-quad meshes, moving sigma layers, hydrostatic circulation, heat exchange, bounded scalar transport, settling and reactions | Establish predictive field performance. DeGray's seasonal temperature bias and excess deep warming remain unresolved. General non-hydrostatic flow lies outside the present formulation |
| Reservoir workflows | Imported mesh packages, meteorology, open boundaries, scheduled sources, outlet groups and internal transfers, process budgets, layered results | A new site's bathymetry, wet domain, boundary data, numerical convergence and observations require their own checks |
| SWMM coupling | Recorded and live one-way water, heat and mass transfers, receipts, rollback and native/replay comparisons | Receiving-stage feedback, flow reversal, multiple receivers in the native export path, and coordinated durable restart |
| Sensitivity and uncertainty | Python ensembles and finite differences, conditional native scalar and reactive JVP/VJP, controlled thermal-column derivatives and SDK replay | General reservoir thermal/momentum feedback, settling, general geometry and end-to-end coupled gradients |
| Execution and release | CPU core, optional OpenMP, loadable component, C ABI, Python shared-library bindings and CI builds | Clean CPU installation/platform and release qualification across supported environments, accessibility review, and separate GPU implementation/qualification evidence |

## Acceleration roadmap

@subpage fvq_kokkos sets out the CPU baseline, barotropic and layered transport ports, SWMM2D Metal worker precedent and hardware acceptance tests.

## Verified build

At engine revision `43bf92d`, a macOS shared CPU build with NetCDF, a GDAL-enabled SDK, and the DeGray and Bellinge fixtures passed 405 of 406 registered tests. The one skipped test exercises the NetCDF-disabled error path. The reactive, scheduled operations and recorded SWMM receiver examples completed 20, 18 and 4 workflow intervals respectively. This run exercises the native and Python interfaces and the example input/output paths. The field results and live Bellinge exchange cited above come from the repository qualification studies.

For the numerical evidence see @ref fvq_verification. For changes in scope between increments consult the [changelog](../../CHANGELOG.md), the [DeGray qualification record](../../verification/degray/README.md) and the [SWMM exchange example](../../examples/swmm_reservoir/README.md). Earlier entries describe the state at that increment.
