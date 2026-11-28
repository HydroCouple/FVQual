@page fvq_quality_ref_ch7_reactions Chapter 7: Reaction Networks and the Expression Language

@tableofcontents

## 7.1 Purpose and scope

A reaction network is a set of rate laws, one or more per species, each an arithmetic expression over
the species, a few engine-computed fields and named constants. FVQual integrates the network in every
cell after transport and settling (@ref fvq_quality_ref_ch8_integration). The network is data, not
code, as in CE-QUAL-W2 and EPANET-MSX (Shang et al., 2008): adding a constituent or changing a decay
law does not mean recompiling the engine.

This chapter defines what a rate law means: which names it may use, how scoped laws at the surface
and bed are converted to concentration rates, how constants are supplied and overridden, and the
grammar and evaluation rules of the expression language. The deck that declares a network is
documented in @ref fvq_engine_ch2_reaction_deck "Engine Manual, Section 2.6"; the C++ builders that
write networks for common models are in @ref fvq_quality_ref_ch9_templates.

## 7.2 From deck to network

A deck reaches the network in two phases, because species must exist before the state is allocated
and rate laws can only be resolved once the solver exists:

1. **Registration** (`ReactionFile::registerSpecies`, during `initialize()`): each `[SPECIES]` row
   becomes a registry entry — a transported Pollutant, or a MsxBenthic store with `BENTHIC` — with its
   units and uniform initial value.
2. **Configuration** (`ReactionFile::configure`, during `prepare()`): `[CONSTANTS]` become network
   constants, `[RATES]` become rate laws (`ReactionNetwork::addRate`, parsed immediately), `[SETTLING]`
   rows configure the settling set (@ref fvq_quality_ref_ch6_settling) and `[LIGHT]` rows set specific
   attenuation (@ref fvq_quality_ref_ch3_light).
3. **Compilation** (`InternalModeSolver::compileReactions` → `ReactionNetwork::compile`): every name in
   every law is resolved against the solver's own registry. A step refuses to run with laws that have
   not been compiled (`reaction network has rate laws but has not been compiled; call compileReactions()`),
   so a misconfigured network stops before any state is transported but unreacted.

A composition supplies a deck as `kinetics_file` or as the inline `reaction_deck` section, not both
(`choose an inline reaction deck or kinetics_file, not both`). A species with no rate law is
transported and not reacted: a conservative tracer is expressed by saying nothing about it.

## 7.3 Rate scopes and area conversion {#fvq_reactions}

Each law has a scope, required in a deck:

| Scope (deck keyword) | Acts in | Units of the expression |
| --- | --- | --- |
| `WATER` (`RateScope::WaterColumn`) | every cell | concentration per second |
| `SURFACE` (`RateScope::Surface`) | the top cell of each column | mass per unit area per second |
| `BED` (`RateScope::Bed`) | the bottom cell of each column | mass per unit area per second |

A one-layer column is both surface and bed, and both scoped laws act in its single cell: a shallow
pond reaerates and exerts sediment demand on the same water.

For a water-column (transported) species \f$j\f$ the local rate in cell \f$i\f$ is the **sum** of the laws
that apply there:

\f[ \frac{\mathrm{d}C_{j,i}}{\mathrm{d}t} = r^{W}_{j}(\mathbf v_i) + \delta^{\mathrm{top}}_{i}\, a^{S}_{i}\, r^{S}_{j}(\mathbf v_i) + \delta^{\mathrm{bed}}_{i}\, a^{B}_{i}\, r^{B}_{j}(\mathbf v_i) , \f]

where \f$\mathbf v_i\f$ is the vector of variable values in cell \f$i\f$ (Section 7.4),
\f$\delta^{\mathrm{top}}, \delta^{\mathrm{bed}}\f$ are 1 in the top or bottom cell and 0 elsewhere, and the
area-to-volume factors are

\f[ a^{S}_{i} = \frac{A_{0}}{V_i},\quad a^{B}_{i} = \frac{A_{L}}{V_i} \quad \mathrm{(hypsography)}, \qquad a^{S}_{i} = a^{B}_{i} = \frac{1}{h_i} \quad \mathrm{(prism)} , \f]

with \f$A_0\f$ and \f$A_L\f$ the areas of the cell's top (surface) and bottom (bed) interfaces. The engine
performs the conversion so that an areal flux, such as a sediment oxygen demand in g/m²/s or a
reaeration velocity times a deficit, removes the same mass per unit area whatever the layering.
Asking the modeler to divide by `__THICKNESS__` instead would produce a demand that silently scales
with the layer count. Laws in different scopes for one species add into one derivative rather than
being applied one after another, which would introduce a splitting error between terms of the same
equation for no reason. Two laws for the same species in the same scope are refused
(`species '<id>' already has a rate law in this scope`): summing them would be well defined, but
writing a law twice is far more often a mistake.

For a benthic store \f$b\f$ the value is already mass per area, so its laws are used without conversion
and act only in bed cells:

\f[ \frac{\mathrm{d}C_{b,i}}{\mathrm{d}t} = \delta^{\mathrm{bed}}_{i}\,\bigl(r^{W}_{b}(\mathbf v_i) + r^{B}_{b}(\mathbf v_i)\bigr) . \f]

A `SURFACE` law on a store is refused (`a benthic inventory rate cannot be surface-scoped`).

The scope is enforced by one mechanism, the cell-position flags (`Kinetics::CellPosition`) that the
solver builds once at initialization; the factors are computed for every cell and simply unused away
from the scope. The hypsographic factors are supplied only when the mesh has hypsography and a law is
scoped; otherwise the prism factor \f$1/h_i\f$ applies.

A consequence worth checking in any areal model: under hypsography the bed factor uses the area of the
deepest interface, not the sloping bank contact, and a benthic store is per plan area. A pair of
bed laws exchanging the same areal rate between a store and the water therefore conserves only on a
prismatic column (@ref fvq_quality_ref_ch6_settling "Section 6.6").

## 7.4 Names a rate law may use

`ReactionNetwork::compile` builds one variable table, in this order, and binds every name in every law
to a position in it:

1. **Every registered species**, in registry order: `__TEMPERATURE__` (always first in a component
   run), the deck's species, species named by `recorded_inflows`, then `conservative_species`. Every
   species is visible to every law, whether or not it reacts.
2. **Three derived fields**, engine-computed per cell and not transported:

   | Name | Meaning | Units |
   | --- | --- | --- |
   | `__LIGHT__` | layer-mean irradiance of the kinetics light field (@ref fvq_quality_ref_ch3_light) | W/m² |
   | `__DEPTH__` | depth of the cell center below the free surface, \f$z_{\mathrm{surface}} - \frac{1}{2}(z_k + z_{k+1})\f$ | m |
   | `__THICKNESS__` | cell thickness | m |

3. **The constants**, in declaration order.

Names are resolved **without regard to case**, and the first match in the table wins. A constant named
`k` and a species named `K` both register (the collision check compares exact strings), and every
`k` in a law then binds to the species. Keep names distinct in more than case.

Compilation refuses:

- a law for an unregistered species: `rate law refers to species '<id>', which is not registered`;
- a name that resolves to nothing:
  `rate law for '<id>' refers to <n> name(s) that are neither a species, a derived field, nor a constant: <text>`
  — an unbound name would otherwise evaluate as zero and turn a typo into a law that runs;
- a species named like a derived field: `species '<name>' collides with a reserved derived-field name`;
- a constant named like a species: `constant '<name>' collides with a species of the same name`.

At integration, a law that reads a derived field the caller did not supply is refused
(`a rate law references <name> but that field was not supplied`); the solver supplies all three. A
derived field is only as good as its source: in composition runs `__LIGHT__` is zero everywhere
(@ref fvq_quality_ref_ch3_light "Section 3.5").

Two kinds of species id cannot be written in an expression: an id containing `-` (legal in the
registry, but `-` is subtraction in an expression), and an id spelled like a function name such as
`exp` or `min`, which the tokenizer reads as the function.

## 7.5 Constants and their overrides

`[CONSTANTS]` rows give a name and a value. Values in a deck are numeric expressions evaluated once,
with no spaces and no names (`'<text>' refers to '<name>', but a numeric field cannot use variables`),
so a per-day coefficient is written `0.23/86400`. A constant's name must be new
(`constant '<name>' is already defined`).

The composition argument `reaction_constants` overrides constants by name (values in deck units). At
`prepare()` the component checks every override names a deck constant and is finite
(`reaction_constants names must exist in the deck and values must be finite`), rewrites the argument to
list every constant in declaration order with its current value, and applies them; at the start of
each `update()` it applies the argument's values again (`reaction constant must be finite`;
`reaction_constants identifiers changed; reinitialize the component` if the list of names was
edited), so an override changed between coupling intervals takes effect for the next one. `ReactionNetwork::setConstant`
changes a compiled constant without rebinding names; the C API equivalent is
`fvq_sim_set_reaction_constant`. The argument is also the differentiable parameter of
@ref fvq_quality_ref_ch10_derivatives.

## 7.6 The expression language

The evaluator is FVQual's copy of OpenSWMM's `MathExpr`, itself from SWMM's `mathexpr.c`; FVQual adds
a well-formedness check.

### 7.6.1 Tokens

| Token | Form |
| --- | --- |
| Number | digits and `.`, with an optional exponent `e` or `E` and sign: `2`, `0.5`, `.5`, `2.3e-5` |
| Name | a letter or `_`, then letters, digits and `_` |
| Function | a name matching the table of Section 7.6.3, case-insensitively |
| Operators | `+`, `-`, `*`, `/`, `^`, parentheses, and `,` between the two arguments of `min` and `max` |
| Whitespace | ignored |

A `-` at the start, after `(`, after `,` or after another operator is unary minus. **Any other
character is skipped without an error**: `k*A$` evaluates as `k*A`. A skipped character usually leaves
an expression that fails the well-formedness check, but not always.

### 7.6.2 Precedence and association

| Operator | Precedence | Association |
| --- | --- | --- |
| unary `-` | 4 (highest) | right |
| `^` | 3 | right |
| `*`, `/` | 2 | left |
| `+`, `-` | 1 | left |

Unary minus binds tighter than exponentiation: `-3 ^ 2` is \f$(-3)^2 = 9\f$, as in a spreadsheet and
unlike mathematical notation and Python. The rule is inherited from the shared OpenSWMM lineage and
kept so that an expression means the same in both. Write `0 - 3 ^ 2` (−9) or `(0 - 3) ^ 2` (9) to be
explicit. `2 ^ 3 ^ 2` is \f$2^{9} = 512\f$.

The infix text is converted to postfix by the shunting-yard algorithm and must be **well formed**:
evaluating it must never underflow the operand stack and must leave exactly one value. `2 +`, `* 3`,
`(2 + 3`, `2 + 3)`, `exp(` and the empty string are refused
(`rate law for '<id>' is not a valid expression: <expression>`). A function name written without
parentheses is accepted and applies to everything after it up to the end of the enclosing group
(`exp 2 + 1` is \f$e^{3}\f$); always write the parentheses.

### 7.6.3 Functions and their safeguards

| Function | Value | Safeguard in the runtime evaluator |
| --- | --- | --- |
| `abs(x)` | \f$\vert x\vert\f$ | — |
| `sgn(x)` | 1, 0 or −1 | — |
| `step(x)` | 1 if \f$x \ge 0\f$, else 0 | — |
| `sqrt(x)` | \f$\sqrt{x}\f$ | 0 for \f$x < 0\f$ |
| `exp(x)` | \f$e^{x}\f$ | — |
| `log(x)` | \f$\ln x\f$ | 0 for \f$x \le 0\f$ |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan` | standard (radians) | none; `asin`, `acos` outside [−1, 1] give NaN |
| `min(a, b)`, `max(a, b)` | two arguments | — |
| `cot`, `sinh`, `cosh`, `tanh`, `coth`, `log10`, `acot` | parsed | **not evaluated: each returns its argument** (Section 7.7) |
| `a / b` | \f$a/b\f$ | 0 when \f$b = 0\f$ |
| `a ^ b` | `std::pow(a, b)` | none; a negative base with a non-integer exponent gives NaN |

The zero results for division by zero, a negative square root and a nonpositive logarithm keep a law
finite at a boundary of its domain, but they also hide a law that has wandered outside it; they are
not the mathematical values. NaN from `pow`, `asin` or `acos` is accepted by the integrator and
written to the state (@ref fvq_quality_ref_ch8_integration "Section 8.6").

### 7.6.4 Evaluation

Rate laws are evaluated by `evaluate_fast`: names are bound to table positions once, and each
evaluation runs the postfix sequence on a fixed operand stack of 32 values on the C stack, with no
allocation and no string lookup. The stack depth is not checked: an expression that holds more than
32 operands pending at once — for example 33 terms nested to the right, `a + (b + (c + ...))` — writes
past it. Left-associated sums such as `a + b + c + ...` need a depth of two whatever their length.
Numeric deck fields are evaluated once by the checked `evaluate` path.

## 7.7 Functions the runtime evaluator does not implement

The parser recognizes `cot`, `sinh`, `cosh`, `tanh`, `coth`, `log10` and `acot`, and the checked
evaluator `evaluate` computes them, but the fast evaluator that integrates rate laws has no case for
them, so each leaves its argument unchanged: `tanh(2)` evaluates as 2 and `log10(100)` as 100. A deck
using them parses, compiles and runs without a warning and gives wrong rates. The test of the function
table (`KineticsExpression.FunctionsMatchTheStandardLibrary`) checks `tanh` through `evaluate`, not
through `evaluate_fast`, which is why it passes.

A check run in this edition's artifacts gave five species zero initial value and constant rates of
\f$f(x)/1000\f$ per second for 10 s in a one-cell basin, so each should end at \f$0.01 f(x)\f$:

| Rate law | Expected final value | FVQual result |
| --- | --- | --- |
| `tanh(2) / 1000` | 0.009640 | 0.020000 |
| `log10(100) / 1000` | 0.020000 | 1.000000 |
| `sinh(1) / 1000` | 0.011752 | 0.010000 |
| `exp(1) / 1000` | 0.027183 | 0.027183 |

Until the evaluator is corrected, write these functions out: \f$\log_{10}x\f$ as `log(x) / 2.302585092994046`,
\f$\tanh x\f$ as `(exp(x) - exp(0 - x)) / (exp(x) + exp(0 - x))`, \f$\sinh x\f$ and \f$\cosh x\f$ from `exp`,
\f$\cot x\f$ as `cos(x) / sin(x)`, \f$\mathrm{acot} x\f$ as `atan(1 / x)`.

## 7.8 Conservation and diagnostics

Transport conserves by construction; a reaction network conserves only what its laws are written to
conserve. `A → B` written as

```text
[RATES]
A  WATER  0 - k * A * (1 + B / cref)
B  WATER  k * A * (1 + B / cref)
```

conserves \f$A + B\f$ in every cell to the integrator's tolerance, because the two rates are equal and
opposite; `-k * A` alone does not, and both are legitimate to ask for. The engine cannot decide which
was meant and does not try. Instead `diagnostics()` reports, after each integration,
the smallest value any reacting species reached (`minimumValue`), the number of cells in which a
species went negative (`negativeCells`), the number of cells whose integration failed
(`unconvergedCells`) and the number of cells integrated (`integrations`; every cell, including cells
with no applicable law). Negative values are not clamped: a clamp would restore plausibility while
destroying the mass balance. The component does not surface these diagnostics; the ledger's
`budget_<id>_reaction` term and the residual are the observable evidence in a composition run.

## 7.9 Assumptions and limitations

- Laws are evaluated with all non-reacting species and the derived fields frozen at their
  post-transport, post-settling values for the whole step.
- Names bind case-insensitively; ids with `-` or spelled like functions are not usable in expressions.
- Seven parsed functions are not evaluated (Section 7.7).
- The operand stack depth is not checked (Section 7.6.4).
- Unknown characters are skipped silently.
- Division by zero, `sqrt` of a negative and `log` of a nonpositive number return 0.
- Bed exchange pairs conserve only on prismatic columns (Section 7.3).

## 7.10 Verification

| Test | What it shows |
| --- | --- |
| `KineticsExpression.ArithmeticMatchesTheSameFormulaInCpp`, `KineticsExpression.UnaryMinusBindsTighterThanExponentiation`, `KineticsExpression.FunctionsMatchTheStandardLibrary`, `KineticsExpression.VariablesBindByNameAndEvaluateFromTheArray`, `KineticsExpression.MalformedExpressionsAreRejected` (`tests/test_kinetics_numerics.cpp`) | Precedence and association against the compiler's evaluation, `-3^2 = 9`, the function table through `evaluate`, agreement of `evaluate_fast` with `evaluate` for a bound expression, and refusal of malformed text |
| `ReactionNetwork.MalformedConfigurationIsRefused`, `ReactionNetwork.AnUnresolvableNameIsCaughtAtCompileTime`, `ReactionNetwork.ARateLawForAnUnregisteredSpeciesIsRefused`, `ReactionNetwork.ASpeciesNamedLikeADerivedFieldIsRefused`, `ReactionNetwork.OneLawPerScopePerSpecies` (`tests/test_reactionnetwork.cpp`) | The configuration refusals of Sections 7.3–7.4 |
| `ReactionNetwork.AClosedNetworkConservesTheSumItWasWrittenToConserve`, `ReactionNetwork.AnOpenNetworkIsAllowedToLoseMass`, `ReactionNetwork.AZeroOrderSinkGoesNegativeAndSaysSo` | Conservation follows the laws; a sink driven negative is reported, not clamped |
| `ReactionNetwork.ABedLawTouchesOnlyTheCellAgainstTheBed`, `ReactionNetwork.ABedLawIsNotEvaluatedAwayFromTheBed`, `ReactionNetwork.ASurfaceLawActsAtTheTopAndABedLawAtTheBottom`, `ReactionNetwork.AOneLayerColumnIsBothSurfaceAndBed`, `ReactionNetwork.WaterColumnAndBedLawsAddInTheBedCell` | Scope placement and summation |
| `ReactionNetwork.AnArealBedFluxRemovesTheSameMassAtAnyLayerCount`, `ReactionNetwork.ASurfaceFluxIsAlsoLayerCountInvariant` | An areal flux removes the same mass whatever the number of layers |
| `ReactionNetwork.AReferencedFieldThatWasNotSuppliedIsRefused`, `ReactionNetwork.AnUnusedFieldNeedNotBeSupplied`, `ReactionNetwork.SpeciesDerivedFieldsAndConstantsCoexistInOneExpression`, `ReactionNetworkSolver.DepthAndThicknessComeFromTheMesh`, `ReactionNetworkSolver.TemperatureIsAddressableByItsRegistryId` | Derived fields and temperature as names |
| `ReactionNetworkSolver.TheSolverPutsSurfaceExchangeAtTheShallowestCell`, `ReactionNetworkSolver.TheSolverPutsTheBenthicFluxAtTheDeepestCell`, `ReactionNetworkSolver.AnUncompiledNetworkRefusesTheStepBeforeChangingAnything` | Placement through the solver, and the compile guard |
| `Hypsography.ScopedWaterReactionUsesActualSurfaceAndBottomContact`, `Hypsography.BenthicInventoryRatesRetainArealUnitsAndActOnlyAtBed` (`tests/test_hypsography.cpp`) | On a tapered column a unit areal flux adds 100 kg through the 100 m² surface of a 160 m³ cell and removes 20 kg through the 20 m² bed of an 80 m³ cell; a store's inventory is its value times the plan area |
| `ReactionNetwork.InvalidInterfaceFactorsAreRefusedBeforeStateChanges`, `ReactionNetwork.AStoredBenthicInventoryCannotReactAtTheAtmosphere` | Refusals for bad factors and surface-scoped store laws |
| `ReactionFile.*` (`tests/test_reactionfile.cpp`) | Deck parsing, arithmetic numeric fields, a file and a template producing the same model, and line-numbered refusals |
| Writer D check `checks/expression-functions` (artifacts of this edition) | The results of Section 7.7 |

The application exercise @ref fvq_application_ch2_reaction_experiment changes the constant of the
`A → B` law above and follows the effect on both species.

## 7.11 Source map

| Step | File | Function |
| --- | --- | --- |
| Laws, constants, scope rules, binding | `src/kinetics/reactionnetwork.cpp` | `ReactionNetwork::addRate`, `ReactionNetwork::addConstant`, `ReactionNetwork::compile`, `ReactionNetwork::setConstant` |
| Local derivative and diagnostics | `src/kinetics/reactionnetwork.cpp` | `ReactionNetwork::integrate` |
| Tokenizer, parser, evaluators | `src/kinetics/expression.cpp` | `parse`, `bind_variables`, `evaluate`, `evaluate_fast` |
| Deck to network | `src/kinetics/reactionfile.cpp` | `ReactionFile::parse`, `ReactionFile::registerSpecies`, `ReactionFile::configure` |
| Derived fields and factors | `src/hydro/internalmode.cpp` | `InternalModeSolver::step`, `InternalModeSolver::updateCellDepth`, `InternalModeSolver::compileReactions` |
| Constant overrides | `src/component/fvqualdifferentiation.cpp` | `FVQualComponent::configureDifferentiation`, `FVQualComponent::applyReactionParameters` |
