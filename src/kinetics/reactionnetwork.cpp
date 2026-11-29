// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin

#include "fvqual/kinetics/reactionnetwork.h"

#include "fvqual/kinetics/odesolver.h"
#include "fvqual/parallel.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>

namespace FVQual::Kinetics {

namespace {

//! Relative accuracy asked of the reaction integrator.
constexpr double kTolerance = 1.0e-8;

} // namespace

bool ReactionNetwork::addConstant(const std::string &name, double value,
                                  std::string &message)
{
    if (name.empty())
    {
        message = "a constant needs a name";
        return false;
    }

    if (std::find(m_constantNames.begin(), m_constantNames.end(), name) !=
        m_constantNames.end())
    {
        message = "constant '" + name + "' is already defined";
        return false;
    }

    m_constantNames.push_back(name);
    m_constantValues.push_back(value);
    m_compiled = false;

    message.clear();
    return true;
}

bool ReactionNetwork::addRate(const std::string &speciesId,
                              const std::string &expression, std::string &message)
{
    return addRateImpl(speciesId, expression, RateScope::WaterColumn, message);
}

bool ReactionNetwork::addRate(const std::string &speciesId,
                              const std::string &expression, RateScope scope,
                              std::string &message)
{
    return addRateImpl(speciesId, expression, scope, message);
}

bool ReactionNetwork::addRateImpl(const std::string &speciesId,
                                  const std::string &expression, RateScope scope,
                                  std::string &message)
{
    if (speciesId.empty())
    {
        message = "a rate law needs a species";
        return false;
    }

    for (const Rate &rate : m_rates)
    {
        if (rate.id == speciesId && rate.scope == scope)
        {
            // Two laws for one species *in the same scope* is ambiguous rather
            // than additive: the modeller either meant to sum them into one
            // expression or made a mistake, and guessing which would be worse
            // than refusing. Different scopes are a different matter — they are
            // distinct processes, and where they overlap their rates add.
            message = "species '" + speciesId +
                      "' already has a rate law in this scope";
            return false;
        }
    }

    Rate rate;
    rate.id    = speciesId;
    rate.text  = expression;
    rate.scope = scope;

    if (parse(expression, rate.expression) != 0 || !rate.expression.valid)
    {
        message = "rate law for '" + speciesId + "' is not a valid expression: " +
                  expression;
        return false;
    }

    m_rates.push_back(std::move(rate));
    m_compiled = false;

    message.clear();
    return true;
}

bool ReactionNetwork::compile(const State::SpeciesRegistry &registry,
                              std::string &message)
{
    m_compiled = false;
    const int species = registry.count();

    // The variable table every expression is bound against: species first, in
    // registry order, then the constants. Species come first so that a bound
    // variable index below `species` is a concentration and can be refreshed
    // from the integrator's state vector without a lookup.
    m_variableNames.clear();
    m_variableNames.reserve(static_cast<size_t>(species) + DerivedCount +
                            m_constantNames.size());

    // Rate laws bind names without regard to case (bind_variables), so two
    // names that differ only in case would make one of them unreachable: the
    // first in the table would take every reference.
    const auto sameIgnoringCase = [](const std::string &a, const std::string &b) {
        return a.size() == b.size() &&
               std::equal(a.begin(), a.end(), b.begin(), [](char x, char y) {
                   return std::tolower(static_cast<unsigned char>(x)) ==
                          std::tolower(static_cast<unsigned char>(y));
               });
    };
    const auto clash = [&](const std::string &name) {
        return std::find_if(m_variableNames.begin(), m_variableNames.end(),
                            [&](const std::string &other) { return sameIgnoringCase(other, name); });
    };
    const std::string caseNote = " (rate-law names are matched without regard to case)";

    for (int s = 0; s < species; ++s)
    {
        const std::string &id = registry.definition(s).id;
        const auto         other = clash(id);
        if (other != m_variableNames.end())
        {
            message = "species '" + *other + "' and '" + id + "' differ only in case" + caseNote;
            return false;
        }
        m_variableNames.push_back(id);
    }

    // Then the engine-computed fields, always present in the table whether or
    // not they are used — their positions have to be fixed for the integration
    // loop to fill them without a lookup.
    const char *const derivedNames[DerivedCount] = {kLight, kDepth, kThickness};

    for (const char *name : derivedNames)
    {
        const auto other = clash(name);
        if (other != m_variableNames.end())
        {
            message = "species '" + *other + "' collides with a reserved derived-field name";
            return false;
        }

        m_variableNames.push_back(name);
    }

    for (const std::string &name : m_constantNames)
    {
        const auto other = clash(name);
        if (other != m_variableNames.end())
        {
            message = *other == name
                          ? "constant '" + name + "' collides with a species of the same name"
                          : "constant '" + name + "' collides with '" + *other + "'" + caseNote;
            return false;
        }

        m_variableNames.push_back(name);
    }

    m_variableTable.clear();
    m_variableTable.reserve(m_variableNames.size());

    for (const std::string &name : m_variableNames)
        m_variableTable.push_back(name.c_str());

    const int variables = static_cast<int>(m_variableTable.size());

    for (bool &used : m_derivedUsed)
        used = false;

    m_reacting.clear();

    for (Rate &rate : m_rates)
    {
        rate.species = registry.indexOf(rate.id);

        if (rate.species < 0)
        {
            message = "rate law refers to species '" + rate.id +
                      "', which is not registered";
            return false;
        }
        rate.arealSpecies = registry.definition(rate.species).kind == State::SpeciesKind::MsxBenthic;
        if (rate.arealSpecies && rate.scope == RateScope::Surface)
        {
            message = "a benthic inventory rate cannot be surface-scoped";
            return false;
        }

        // One slot per reacting species, shared by every scope's law for it, so
        // the rates add into one derivative instead of being applied in turn.
        const auto existing = std::find(m_reacting.begin(), m_reacting.end(),
                                        rate.species);

        if (existing == m_reacting.end())
        {
            rate.slot = static_cast<int>(m_reacting.size());
            m_reacting.push_back(rate.species);
        }
        else
        {
            rate.slot = static_cast<int>(std::distance(m_reacting.begin(), existing));
        }

        // A scoped law is areal, and the engine divides by thickness to make it
        // a concentration rate — so the thickness field is needed whether or not
        // the expression mentions it.
        if (rate.scope != RateScope::WaterColumn && !rate.arealSpecies)
            m_derivedUsed[DerivedThickness] = true;

        // A '-' in a rate law is subtraction, so a hyphenated species id cannot
        // be read there: `k*NO3-N` is `k*NO3 - N`, and it runs, silently wrong,
        // when `NO3` and `N` are names. Refuse a law that writes one as a whole
        // name (case-insensitively, like binding), naming the species.
        for (int s = 0; s < species; ++s)
        {
            const std::string &id = registry.definition(s).id;
            if (id.find('-') == std::string::npos)
                continue;
            const auto nameCharacter = [](char c) {
                return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
            };
            for (size_t at = 0; at + id.size() <= rate.text.size(); ++at)
            {
                if (!sameIgnoringCase(rate.text.substr(at, id.size()), id) ||
                    (at > 0 && nameCharacter(rate.text[at - 1])) ||
                    (at + id.size() < rate.text.size() && nameCharacter(rate.text[at + id.size()])))
                    continue;
                std::string renamed = id;
                std::replace(renamed.begin(), renamed.end(), '-', '_');
                message = "rate law for '" + rate.id + "' writes species '" + id +
                          "', but '-' in a rate law is subtraction; rename the species (for example '" +
                          renamed + "')";
                return false;
            }
        }

        // Every name in the expression must resolve. An unbound name would
        // otherwise evaluate as zero, turning a typo into a rate law that runs
        // and is silently wrong — the failure mode this whole check exists to
        // prevent.
        const int bound = bind_variables(rate.expression, m_variableTable.data(),
                                         variables);

        int used = 0;

        for (const Token &token : rate.expression.postfix)
        {
            if (token.type == TokenType::VARIABLE)
                ++used;
        }

        if (bound != used)
        {
            message = "rate law for '" + rate.id + "' refers to " +
                      std::to_string(used - bound) +
                      " name(s) that are neither a species, a derived field, nor a "
                      "constant: " + rate.text;
            return false;
        }

        // Record which derived fields this law reads, so integrate() can refuse
        // when one of them was not supplied.
        for (const Token &token : rate.expression.postfix)
        {
            if (token.type != TokenType::VARIABLE)
                continue;

            const int offset = token.var_idx - species;

            if (offset >= 0 && offset < DerivedCount)
                m_derivedUsed[offset] = true;
        }
    }

    // Workspace, one slice per thread.
    const size_t threads = static_cast<size_t>(maxThreads());

    m_values.assign(static_cast<size_t>(variables) * threads, 0.0);
    m_y.assign(m_reacting.size() * threads, 0.0);

    m_compiled = true;

    message.clear();
    return true;
}

bool ReactionNetwork::usesLight() const noexcept
{
    return m_derivedUsed[DerivedLight];
}

bool ReactionNetwork::setConstant(const std::string &name,double value,std::string &message)
{
    const auto it=std::find(m_constantNames.begin(),m_constantNames.end(),name);
    if(it==m_constantNames.end() || !std::isfinite(value)) {
        message="reaction constant must exist and have a finite value";return false;
    }
    m_constantValues[static_cast<size_t>(it-m_constantNames.begin())]=value;
    message.clear();return true;
}

bool ReactionNetwork::usesCellPosition() const noexcept
{
    for (const Rate &rate : m_rates)
    {
        if (rate.scope != RateScope::WaterColumn || rate.arealSpecies)
            return true;
    }

    return false;
}

namespace {

//! Whether \p scope applies to a cell carrying \p flags.
[[nodiscard]] bool appliesAt(RateScope scope, unsigned char flags) noexcept
{
    switch (scope)
    {
        case RateScope::WaterColumn:
            return true;
        case RateScope::Bed:
            return (flags & CellAtBed) != 0;
        case RateScope::Surface:
            return (flags & CellAtSurface) != 0;
    }

    return false;
}

} // namespace

bool ReactionNetwork::integrate(const State::SpeciesRegistry &registry,
                                State::StateStore &state, int64_t cellCount, double dt,
                                std::string &message, const DerivedFields &fields,
                                std::span<const unsigned char> position)
{
    if (m_rates.empty())
    {
        m_diagnostics = ReactionDiagnostics{};
        message.clear();
        return true;
    }

    if (!m_compiled)
    {
        message = "the reaction network must be compiled before it is integrated";
        return false;
    }

    if (!(dt > 0.0))
    {
        message = "reaction interval must be positive";
        return false;
    }

    const int species   = registry.count();
    const int variables = static_cast<int>(m_variableTable.size());
    const int reacting  = static_cast<int>(m_reacting.size());
    const int laws      = static_cast<int>(m_rates.size());

    const bool scoped = usesCellPosition();

    for (const auto field : {fields.surfaceAreaPerVolume, fields.bedAreaPerVolume})
    {
        if (field.empty()) continue;
        if (static_cast<int64_t>(field.size()) < cellCount ||
            !std::all_of(field.begin(), field.end(), [](double x) {
                return std::isfinite(x) && x >= 0.0;
            }))
        {
            message = "scoped reaction area/volume fields must cover all cells with finite non-negative values";
            return false;
        }
    }

    if (scoped && static_cast<int64_t>(position.size()) < cellCount)
    {
        message = "a rate law is bed- or surface-scoped but the cell-position "
                  "flags cover " +
                  std::to_string(position.size()) + " of " +
                  std::to_string(cellCount) + " cells";
        return false;
    }

    // A referenced field that was not supplied is refused here. Ablating this
    // check does not produce a quiet zero as I first assumed — it segfaults,
    // because the integration loop indexes the span directly. So this is a
    // bounds guard first and a diagnostic second.
    const std::span<const double> derived[DerivedCount] = {fields.light, fields.depth,
                                                           fields.thickness};

    const char *const derivedNames[DerivedCount] = {kLight, kDepth, kThickness};

    for (int d = 0; d < DerivedCount; ++d)
    {
        if (!m_derivedUsed[d])
            continue;

        // One check, two messages. An earlier version tested emptiness
        // separately, which an ablation showed to be dead code: an empty span
        // has size zero and so already fails the length test. The distinction
        // that survives is only in what the caller is told.
        if (static_cast<int64_t>(derived[d].size()) < cellCount)
        {
            message = derived[d].empty()
                          ? std::string("a rate law references ") + derivedNames[d] +
                                " but that field was not supplied"
                          : std::string("the ") + derivedNames[d] + " field covers " +
                                std::to_string(derived[d].size()) + " cells but " +
                                std::to_string(cellCount) + " were asked for";
            return false;
        }
    }

    // The workspace was sized at compile() time from the then-current thread
    // count. A host that raises it afterwards — omp_set_num_threads() from an
    // embedding application or a Python binding — would otherwise have threads
    // indexing past the end of these buffers, which corrupts memory silently
    // rather than failing.
    const size_t threads = static_cast<size_t>(maxThreads());

    if (m_values.size() < static_cast<size_t>(variables) * threads)
        m_values.assign(static_cast<size_t>(variables) * threads, 0.0);

    if (m_y.size() < m_reacting.size() * threads)
        m_y.assign(m_reacting.size() * threads, 0.0);

    double  minimum    = std::numeric_limits<double>::max();
    int64_t negatives  = 0;
    int64_t unconverged = 0;
    int64_t nonfinite   = 0;
    int64_t firstFailed = std::numeric_limits<int64_t>::max();

    FVQual_PARALLEL_FOR_CLAUSES(reduction(min : minimum)
                                reduction(+ : negatives)
                                reduction(+ : unconverged)
                                reduction(+ : nonfinite)
                                reduction(min : firstFailed))
    for (int64_t cell = 0; cell < cellCount; ++cell)
    {
        const size_t slot = static_cast<size_t>(threadIndex());

        double *values = m_values.data() + slot * static_cast<size_t>(variables);
        double *y      = m_y.data() + slot * static_cast<size_t>(reacting);

        // Every species is visible to every rate law, whether or not it reacts:
        // a decay rate that depends on temperature is the normal case, not a
        // special one.
        for (int s = 0; s < species; ++s)
            values[s] = state.speciesAt(s, cell);

        for (int d = 0; d < DerivedCount; ++d)
        {
            values[species + d] =
                m_derivedUsed[d] ? derived[d][static_cast<size_t>(cell)] : 0.0;
        }

        for (int c = 0; c < static_cast<int>(m_constantValues.size()); ++c)
        {
            values[species + DerivedCount + c] =
                m_constantValues[static_cast<size_t>(c)];
        }

        for (int r = 0; r < reacting; ++r)
            y[r] = state.speciesAt(m_reacting[static_cast<size_t>(r)], cell);

        const unsigned char flags =
            position.empty() ? CellInterior : position[static_cast<size_t>(cell)];

        // The optional interface area/volume factors retain finite-volume
        // fluxes under depth-varying storage. Thickness is the prism fallback
        // and remains the geometric thickness exposed to rate expressions.
        //
        // Computed for every cell, not only scoped ones, even though only
        // scoped ones use it. An earlier version zeroed it away from the bed,
        // which made it a *second* mechanism enforcing scope — and an ablation
        // showed that removing the scope check below then changed nothing, so
        // nothing was testing it. One mechanism, and it is the check.
        const double perThickness =
            scoped && !fields.thickness.empty() ? 1.0 / fields.thickness[static_cast<size_t>(cell)] : 0.0;
        const double surfaceFactor = fields.surfaceAreaPerVolume.empty()
            ? perThickness : fields.surfaceAreaPerVolume[static_cast<size_t>(cell)];
        const double bedFactor = fields.bedAreaPerVolume.empty()
            ? perThickness : fields.bedAreaPerVolume[static_cast<size_t>(cell)];

        // The reacting species are refreshed from the integrator's state on
        // every derivative evaluation; the rest stay frozen through the
        // sub-step, which is what makes this a split operator rather than a
        // second transport.
        //
        // Rates *accumulate* per species. A species with both a water-column and
        // a bed law gets their sum in one derivative — applying them one after
        // the other would split two terms of the same ODE, which is a
        // discretization error introduced for no reason.
        const auto derivatives = [&](double, const double *current, double *rates) {
            for (int r = 0; r < reacting; ++r)
                values[m_reacting[static_cast<size_t>(r)]] = current[r];

            for (int r = 0; r < reacting; ++r)
                rates[r] = 0.0;

            for (int l = 0; l < laws; ++l)
            {
                const Rate &law = m_rates[static_cast<size_t>(l)];

                if (!appliesAt(law.scope, flags))
                    continue;
                if (law.arealSpecies && !(flags & CellAtBed))
                    continue;

                const double value = evaluate_fast(law.expression, values);

                rates[law.slot] += law.scope == RateScope::WaterColumn || law.arealSpecies
                                       ? value
                                       : value * (law.scope == RateScope::Surface ? surfaceFactor : bedFactor);
            }
        };

        // The first trial step is the whole interval; the adaptive controller
        // shrinks it as far as a stiff network needs, so a fast reaction costs
        // accuracy in the reaction sub-problem rather than in the whole model's
        // time step.
        const int status =
            Kinetics::integrate(y, reacting, 0.0, dt, kTolerance, dt, derivatives);

        // A failed cell keeps its pre-step values; that is not a reacted state,
        // so the step fails below once every cell has been tried.
        if (status != ODE_OK)
        {
            ++unconverged;
            if (status == ODE_NONFINITE)
                ++nonfinite;
            firstFailed = std::min(firstFailed, cell);
        }

        bool wentNegative = false;

        for (int r = 0; r < reacting; ++r)
        {
            state.speciesAt(m_reacting[static_cast<size_t>(r)], cell) = y[r];

            minimum = std::min(minimum, y[r]);

            if (y[r] < 0.0)
                wentNegative = true;
        }

        if (wentNegative)
            ++negatives;
    }

    m_diagnostics.minimumValue     = minimum;
    m_diagnostics.negativeCells    = negatives;
    m_diagnostics.unconvergedCells = unconverged;
    m_diagnostics.integrations     = cellCount;

    if (unconverged > 0)
    {
        message = "reaction integration failed in " + std::to_string(unconverged) + " of " +
                  std::to_string(cellCount) + " cells (first: cell " +
                  std::to_string(firstFailed) + "): " +
                  (nonfinite > 0
                       ? std::to_string(nonfinite) +
                             " produced a non-finite rate (NaN or infinity); check the rate "
                             "laws for operations undefined at the state reached"
                       : std::string("the adaptive integrator did not reach the tolerance "
                                     "within its step limit; the network may be too stiff "
                                     "for the time step"));
        return false;
    }

    message.clear();
    return true;
}

} // namespace FVQual::Kinetics
