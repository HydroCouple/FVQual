@page fvq_engine_manual FVQual Engine Manual

## DISCLAIMER

FVQual is alpha software, provided on an "as is" basis; the user assumes responsibility for its use.
Its qualified capabilities and the qualification that remains are listed in @ref fvq_status. Check
any application against independent observations before relying on its results.

## ABSTRACT {#fvq_engine_manual_abstract}

FVQual is a three-dimensional unstructured finite-volume model of reservoirs and lakes. It follows
water, heat, water age and dissolved or particulate constituents through terrain-following layers
over a mixed triangle and quadrilateral mesh, with selective withdrawal, hydraulic structures,
open boundaries, surface heat exchange, settling and user-defined reaction networks. It runs as a
HydroCouple model component, from the `fvqual` command line, through a C ABI or from Python, and can
receive water, heat and mass from a drainage-network model such as SWMM.

This manual documents the engine: the objects a model is built from (Chapter 1), every input it
reads (Chapter 2), the files and commands (Chapter 3), what a run reports (Chapter 4), its
programming interfaces (Chapter 5) and its messages (Appendix A). The governing equations are in the
@ref fvq_hydrodynamics_reference_manual "Hydrodynamics" and
@ref fvq_quality_reference_manual "Water Quality" reference manuals; worked investigations are in the
@ref fvq_application_manual "Application Manual".

**Audience.** Model authors, analysts and developers who need to specify a reservoir, run it and
interpret its output.

## Manual Contents

- @subpage fvq_engine_ch1_conceptual_model — CHAPTER 1 - The Conceptual Model
- @subpage fvq_engine_ch2_input_file — CHAPTER 2 - Input File Reference
- @subpage fvq_engine_ch3_files — CHAPTER 3 - Files and Command-Line Operation
- @subpage fvq_engine_ch4_reports — CHAPTER 4 - Reports, Budgets and Output Items
- @subpage fvq_engine_ch5_api — CHAPTER 5 - Programmatic Interfaces: Component, C API and Python
- @subpage fvq_engine_appendix_a_messages — APPENDIX A - Error and Warning Messages

## WHERE THE OLD PAGES WENT {#fvq_engine_manual_provenance}

The engine manual was reorganized on 2026-11-27 to follow the OpenSWMM Engine Manual's layout.

| Former page | Now |
| --- | --- |
| Conceptual model and study design; Prepare the domain and initial state | Chapter 1, Sections 1.1 and 1.2 |
| Composition and argument reference | Chapter 2, Section 2.2 |
| Mesh source files; Inside a mesh package; Build a three-face case | Chapter 2, Section 2.3 |
| Boundary, forcing and reaction input reference; weather records | Chapter 2, Section 2.4 |
| Reaction deck grammar; recorded inflows; CE-QUAL-W2 input directory | Chapter 2, Sections 2.6, 2.7 and 2.8 |
| First run and reaction inputs; Files, output items and reports | Chapter 3 (and Chapter 4 for reports) |
| Integration, output and sensitivities | Chapter 5 |
| Diagnostic messages and recovery | Appendix A |
