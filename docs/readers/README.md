# FVQual reader editions

The engine user manual, application manual and technical formulations manual are available as individual PDFs. The combined PDF and self-contained HTML contain all volumes, the implementation status and the Kokkos plan. Cross-volume references in individual PDFs point to the combined PDF. Keep it beside the individual editions when using those references offline.

To regenerate from the repository root, run `doxygen` followed by `python3 docs/readers/build_readers.py`. The export uses Beautiful Soup 4, Pandoc, XeLaTeX with fvextra, rsvg-convert, STIX Two Text and Menlo. The normal Doxygen build reads checked-in figures and has no PDF toolchain dependency. The order of the reader follows the Doxygen subpage hierarchy.
