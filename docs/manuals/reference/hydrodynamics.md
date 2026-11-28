@page fvq_hydrodynamics_reference_manual FVQual Hydrodynamics Reference Manual

<center>
FVQual Hydrodynamics Reference Manual
=====================================
</center>

@tableofcontents

## Abstract

FVQual is a three-dimensional, hydrostatic, Boussinesq finite-volume model of stratified
reservoirs and lakes. Its horizontal mesh is unstructured (triangles, quadrilaterals and other
simple polygons), and each mesh face is the footprint of one water column divided into
terrain-following sigma layers. This volume documents how FVQual moves water: the governing
equations, the mesh and its control volumes, the explicit depth-averaged (external or barotropic)
mode that carries the surface gravity wave, the three-dimensional (internal or baroclinic) mode
that carries shear, the density-anomaly pressure gradient and the mode-splitting reconciliation,
the equation of state, vertical and horizontal mixing, storage curves and moving layers, the
inflows, withdrawals and hydraulic structures, and the open boundaries and external forcing.

Each chapter states the equations the code solves in their discrete form and in the order the code
applies them, names the input key and default of every coefficient, lists the numerical safeguards
and the limitations, cites the tests and verification cases that exercise each formulation, and
ends with a source map. The heat budget, light field, constituent transport, settling and
reactions are documented in the
@ref fvq_quality_reference_manual "Water Quality Reference Manual"; this volume covers temperature
only where it enters the momentum and pressure terms through density. The input syntax of every key
named here is in @ref fvq_engine_ch2_input_file "Chapter 2 of the Engine Manual".

## How to read this volume

Chapter 1 is the overview and the order of operations; read it first. Chapters 2 and 3 set out the
continuous equations, the sigma coordinate and the mesh. Chapters 4 and 5 describe the two modes and
how they are reconciled. Chapters 6 to 8 cover density and mixing. Chapter 9 covers storage and the
moving layers. Chapters 10 and 11 cover everything that adds, removes or forces water.

Symbols are defined at first use in each chapter, with units. A summary of the conventions shared
with the other volumes is in @ref fvq_symbols. Sources of the published formulations are in
@ref fvq_lineage, and the test inventory is in @ref fvq_verification.

## Chapters

- @subpage fvq_hydro_ref_ch1_overview — Chapter 1: Overview of the Hydrodynamic Model
- @subpage fvq_hydro_ref_ch2_governing_equations — Chapter 2: Governing Equations and Sigma Coordinates
- @subpage fvq_hydro_ref_ch3_mesh — Chapter 3: Horizontal Mesh and Finite-Volume Discretization
- @subpage fvq_hydro_ref_ch4_barotropic — Chapter 4: Barotropic (External) Mode
- @subpage fvq_hydro_ref_ch5_internal_mode — Chapter 5: Internal Mode and Baroclinic Pressure
- @subpage fvq_hydro_ref_ch6_equation_of_state — Chapter 6: Equation of State
- @subpage fvq_hydro_ref_ch7_vertical_mixing — Chapter 7: Turbulence and Vertical Mixing
- @subpage fvq_hydro_ref_ch8_horizontal_diffusion — Chapter 8: Horizontal Diffusion and Viscosity
- @subpage fvq_hydro_ref_ch9_storage — Chapter 9: Storage, Moving Sigma Layers, Wetting and Drying
- @subpage fvq_hydro_ref_ch10_structures — Chapter 10: Inflows, Selective Withdrawal and Hydraulic Structures
- @subpage fvq_hydro_ref_ch11_boundaries — Chapter 11: Open Boundaries and External Forcing
- @subpage fvq_hydro_ref_references — References

## DISCLAIMER

This software is provided on an "as is" basis and the user assumes responsibility for its use.
The verification cases cited in this volume test the discretization against analytical solutions
and conservation identities. They do not establish the accuracy of a model of a particular site; a
site application needs its own observations and its own evidence.
