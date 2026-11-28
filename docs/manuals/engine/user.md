@page fvq_user FVQual Engine User Manual

**Audience.** Model authors, analysts and developers who need to specify a reservoir, run it and interpret its output. The engine consumes a horizontal mesh or builds an idealized basin. It advances a stratified water column and its constituents over every face.

**Building your own input files?** Start with @ref fvq_meshtext for both accepted mesh grammars, @ref fvq_meshpackage for the NetCDF arrays and indices, and @ref fvq_meshcase for a complete run document with expected results. See @ref fvq_decks for forcing and chemistry records.

1. @subpage fvq_concept — identify the physical objects, conserved quantities and clocks.
2. @subpage fvq_start — install the runner, make a first run, and check its constituent inventory.
3. @subpage fvq_inputs — author a composition, resolve defaults and select input shapes.
4. @subpage fvq_geometry — import the horizontal domain, screen topology and initialize the vertical state.
5. @subpage fvq_forcinginput — specify weather, tributaries, boundaries, structures and reaction inputs.
6. @subpage fvq_files — interpret output files, units, sampling locations and budget columns.
7. @subpage fvq_interfaces — drive the component or C/Python interface and interpret sensitivity products.
8. @subpage fvq_messages — diagnose import, configuration and runtime errors.

Continue to @ref fvq_application for worked investigations or @ref fvq_technical for the governing equations. @ref fvq_lineage identifies the source, implementation and evidence behind the formulations.
