# FVQual manuals {#fvq_manuals}

FVQual follows water, heat and dissolved or particulate constituents through a layered reservoir. Use the engine manual to author a case, the application manual to reproduce an investigation, and the technical formulations manual to trace the governing physics to code and evidence.

- @subpage fvq_user — build the CLI, prepare bathymetry and forcing, run three examples and check the resulting inventories.
- @subpage fvq_application — worked operational, reaction, SWMM and field investigations.
- @subpage fvq_technical — mesh geometry, split-mode hydrodynamics, heat, constituent transport, reaction kinetics and the exchange contract.
- @subpage fvq_status — implemented capabilities, evidence and outstanding qualification.

**Input file reference:** @ref fvq_meshtext · @ref fvq_meshpackage · @ref fvq_meshcase · @ref fvq_decks.

The worked cases use the small synthetic basins shipped with the engine. All commands assume the FVQual repository root and a build directory named `build`.

## Build these manuals locally

From either the FVQual repository root or its `docs` directory, run the following command with Doxygen 1.17.0, Graphviz (`dot`) and Python 3 on your PATH. Both configurations produce the same site:

~~~sh
doxygen
~~~

Open `docs/doxygen/html/index.html` and choose **FVQual manuals**. On macOS, use `open docs/doxygen/html/index.html` from the repository root or `open doxygen/html/index.html` from inside `docs`. This build reads the engine sources and the checked-in figures directly. Figure regeneration is described in @ref fvq_verification.

If Doxygen prints `Doxyfile not found and no input file specified`, check `pwd`, `git branch --show-current` and `ls Doxyfile`. The documentation branch includes a file named `Doxyfile` in both directories. A checkout containing only `docs/Doxyfile.in` has the CMake template without this edition of the manuals. Opening another directory in a file browser does not change the terminal working directory. From any directory you can invoke the checkout's script by its absolute path, for example `/path/to/FVQual/docs/build-manuals.sh`. It changes to the correct source directory and prints the full paths to both HTML landing pages.

If you already have a configured FVQual engine build with its SDK dependencies, you can also enable the CMake documentation target:

~~~sh
cmake -S . -B build -DFVQual_BUILD_DOCS=ON
cmake --build build --target docs
~~~

The CMake target writes `build/docs/doxygen/html/index.html` and logs warnings to `build/docs/doxygen_warnings.log`. CMake uses `docs/Doxyfile.in` to set the version and build output paths.
