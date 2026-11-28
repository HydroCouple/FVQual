@page fvq_application_ch2_reaction_experiment Chapter 2: Change a Reaction Constant

**Question.** With the inlet load and hydraulic trajectory unchanged, how much more A converts to B in six hours if the rate constant doubles? Use the two-face, three-layer case in @ref fvq_engine_ch3_files. Its concentrations are in kg/m³ and its rate constant is in s⁻¹.

1. Run `build/apps/fvqual run examples/reactive_transport/composition.json` and retain its CSV.
2. Copy the complete `examples/reactive_transport` directory to a second directory. Keep `reaction.rxn` beside the copied composition.
3. In the new composition change only `components[0].arguments.reaction_constants.k` from 0.00002 to 0.00004. This named override is what the example uses when compiling the reaction law.
4. Run `build/apps/fvqual run` with the copied `composition.json` as its argument. In each CSV select elapsed second 21600 and index zero for the following scalar outputs.

| Output at six hours | Original k | Doubled k |
|---|---:|---:|
| `inventory_A` (kg) | 0.14198816 | 0.08947020 |
| `inventory_B` (kg) | 0.12961184 | 0.18212980 |
| `budget_A_reaction` (kg) | −0.07961184 | −0.13212980 |
| `budget_A_source_in` (kg) | 0.02160000 | 0.02160000 |
| A+B inventory (kg) | 0.27160000 | 0.27160000 |

Doubling k converts an additional 0.05251796 kg of A. The reaction term grows by less than a factor of two because A and B change during the run and the law depends on both. The inlet supplies exactly the same mass in both runs. At a single monitoring location the response also depends on advection and vertical mixing. Compare basin inventories first, then compare corresponding cells or depths. These values come from forward simulations of the shipped composition and the one-field change above. [Reaction deck](../../../../examples/reactive_transport/reaction.rxn)
