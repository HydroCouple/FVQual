# FVQual reader editions

The engine manual (`FVQual-user-manual.pdf`), the application manual and the technical reference manuals (hydrodynamics and water quality, in `FVQual-technical-manual.pdf`) are available as individual PDFs. The combined PDF and HTML contain all volumes, the implementation status and the Kokkos plan. Cross-volume references in individual PDFs point to the combined PDF. Keep it beside the individual editions when using those references offline. Formulas are typeset in the PDFs; the HTML edition renders them with MathJax 3 from its CDN and shows the TeX source without a connection.

To regenerate from the repository root, run `doxygen` followed by `python3 docs/readers/build_readers.py`. The export uses Beautiful Soup 4, Pandoc, XeLaTeX with fvextra, rsvg-convert, STIX Two Text and Menlo. The normal Doxygen build reads checked-in figures and has no PDF toolchain dependency. The order of the reader follows the Doxygen subpage hierarchy.
