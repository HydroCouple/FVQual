# FVQual manuals {#fvq_manuals}

FVQual follows water, heat and dissolved or particulate constituents through a layered reservoir. Begin with the user manual to build and run a case. Use the technical reference to trace a result to a flux, a numerical assumption or a verification case.

- @subpage fvq_user — build the CLI, prepare bathymetry and forcing, run three examples and check the resulting inventories.
- @subpage fvq_technical — mesh geometry, split-mode hydrodynamics, heat, constituent transport, reaction kinetics and the exchange contract.
- @subpage fvq_status — implemented capabilities, evidence and outstanding qualification.

The worked cases use the small synthetic basins shipped with the engine. All commands assume the FVQual repository root and a build directory named `build`.

## Build these manuals locally

Configure a build with the prerequisites in @ref fvq_start and Doxygen 1.17.0 plus Graphviz. The same target generates the manuals, figures and linked API reference.

~~~sh
cmake -S . -B build -DFVQual_BUILD_DOCS=ON
cmake --build build --target docs
~~~

Open `build/docs/doxygen/html/index.html` and choose **FVQual manuals**. Figure regeneration is described in @ref fvq_verification.
