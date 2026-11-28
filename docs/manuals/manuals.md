# FVQual manuals {#fvq_manuals}

FVQual follows water, heat and dissolved or particulate constituents through a layered reservoir. Use the engine manual to author a case, the application manual to reproduce an investigation, and the technical formulations manual to trace the governing physics to code and evidence.

- @subpage fvq_user — build the CLI, prepare bathymetry and forcing, run three examples and check the resulting inventories.
- @subpage fvq_application — worked operational, reaction, SWMM and field investigations.
- @subpage fvq_technical — mesh geometry, split-mode hydrodynamics, heat, constituent transport, reaction kinetics and the exchange contract.
- @subpage fvq_status — implemented capabilities, evidence and outstanding qualification.

The worked cases use the small synthetic basins shipped with the engine. All commands assume the FVQual repository root and a build directory named `build`.

## Build these manuals locally

From the FVQual checkout containing `Doxyfile` and `docs/manuals/`, run the following command with Doxygen 1.17.0, Graphviz (`dot`) and Python 3 on your PATH:

~~~sh
doxygen
~~~

Open `docs/doxygen/html/index.html` and choose **FVQual manuals**. On macOS, `open docs/doxygen/html/index.html` opens it in the default browser. This build reads the engine sources and the checked-in figures directly. Figure regeneration is described in @ref fvq_verification.

If you already have a configured FVQual engine build with its SDK dependencies, you can also enable the CMake documentation target:

~~~sh
cmake -S . -B build -DFVQual_BUILD_DOCS=ON
cmake --build build --target docs
~~~

The CMake target writes `build/docs/doxygen/html/index.html` and logs warnings to `build/docs/doxygen_warnings.log`. CMake uses `docs/Doxyfile.in` to set the version and build output paths.
