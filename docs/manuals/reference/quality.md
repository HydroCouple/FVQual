@page fvq_quality_reference_manual FVQual Water Quality Reference Manual

<center>
FVQual Water Quality Reference Manual
=====================================
</center>

@tableofcontents

## Abstract

FVQual computes temperature and the concentrations of dissolved and particulate constituents in
stratified reservoirs and lakes on a three-dimensional unstructured mesh of sigma-layered columns.
This volume documents how: the surface heat exchange with the atmosphere, the penetration of shortwave
radiation and the light field, the heat budget of a water column, the conservative transport of every
constituent on the fluxes of the hydrodynamic model, the settling of particulates to a benthic store,
the reaction networks written in a deck and the expression language they use, the adaptive integration
of those networks, the ready-made process templates, and the derivatives of species and temperature
with respect to their initial states and parameters.

Water movement sets the fluxes and residence times; radiation, vertical diffusivity and reaction
rates then determine what happens to the material in each cell. A whole-reservoir inventory checks
conservation, and a depth profile tests whether the material accumulated in the right place; use both
when interpreting a treatment, release or mixing experiment.

Each chapter states the equations the code solves in their discrete form and in the order the code
applies them, names the input key and default of every coefficient, lists the numerical safeguards,
assumptions and limitations, cites the tests and verification cases that exercise each formulation,
and ends with a source map. The flow field, the equation of state and the vertical mixing
coefficients are in the @ref fvq_hydrodynamics_reference_manual "Hydrodynamics Reference Manual"; the
input syntax of every key is in @ref fvq_engine_ch2_input_file "Chapter 2 of the Engine Manual".

## How to read this volume

Chapter 1 sets out what is tracked, how heat is treated as a constituent, and the order of operations
within a step; read it first. Chapters 2 to 4 follow heat: the surface balance, the light field and the
column. Chapters 5 and 6 cover transport and settling, which apply to every constituent. Chapters 7 to 9
cover reactions: the rate laws, their integration, and the templates. Chapter 10 covers derivatives.

Symbols are defined at first use in each chapter, with units; the shared symbols are tabulated in
@ref fvq_quality_ref_ch1_overview "Section 1.6" and the conventions common to all volumes in
@ref fvq_symbols. Sources of the published formulations are in @ref fvq_quality_ref_references and
@ref fvq_lineage, and the test inventory in @ref fvq_verification.

## Manual Contents

- @subpage fvq_quality_ref_ch1_overview — Chapter 1: Overview
- @subpage fvq_quality_ref_ch2_surface_heat — Chapter 2: Surface Heat Exchange
- @subpage fvq_quality_ref_ch3_light — Chapter 3: Penetrating Radiation and Light
- @subpage fvq_quality_ref_ch4_thermal_column — Chapter 4: The Thermal Column
- @subpage fvq_quality_ref_ch5_transport — Chapter 5: Constituent Transport
- @subpage fvq_quality_ref_ch6_settling — Chapter 6: Settling and Bed Exchange
- @subpage fvq_quality_ref_ch7_reactions — Chapter 7: Reaction Networks and the Expression Language
- @subpage fvq_quality_ref_ch8_integration — Chapter 8: Integrating Reactions
- @subpage fvq_quality_ref_ch9_templates — Chapter 9: Process Templates
- @subpage fvq_quality_ref_ch10_derivatives — Chapter 10: Sensitivities and Derivatives
- @subpage fvq_quality_ref_references — References
