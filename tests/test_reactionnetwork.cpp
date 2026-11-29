// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin

/*!
 * \file  test_reactionnetwork.cpp
 * \brief Verification of operator-split reaction kinetics (F6.1b).
 *
 * Two kinds of claim, and they are not the same kind.
 *
 * The engine's own claims are testable as identities: a rate law integrates to
 * its closed form, an unresolvable name is refused at configuration rather than
 * silently read as zero, and a species with no rate law is left alone.
 *
 * The claim a *network* makes is different. Whether constituent mass is
 * conserved depends entirely on whether the rate laws sum to zero across
 * species, which is the modeller's arithmetic and not the engine's. So the
 * conservation gate here does not test the engine — it tests that a network
 * written to conserve actually does, and that one written not to is *allowed*
 * to lose mass rather than being silently corrected. Both are legitimate models,
 * and an engine that quietly fixed the second would be lying about the first.
 *
 * **Ablations these gates were checked against**, because a gate that cannot
 * fail is decoration:
 *
 * - Reaction operator removed from `step()` → three solver gates fail, and the
 *   `profile().reactions` check catches the case where the fixture's rate
 *   constant is what is really zero.
 * - Pre-step compile guard removed → the refusal gate fails, because the step
 *   transports before discovering it cannot react.
 * - `bound != used` check removed from `compile()` → the unresolvable-name gate
 *   fails, and the typo becomes a rate law that evaluates as zero.
 * - Per-thread workspace slicing replaced by a shared slot, at 4 threads →
 *   four gates fail. The threading is verified, not assumed.
 * - The areal-to-volumetric division dropped, and the scope check removed →
 *   three and four gates respectively. The second of those started out
 *   ablation-proof: a zero conversion factor away from the bed was silently
 *   enforcing scope a second time, so the check itself was untested. The
 *   duplicate mechanism was removed rather than the gate weakened.
 */

#include "fvqual/hydro/internalmode.h"
#include "fvqual/kinetics/reactionnetwork.h"
#include "fvqual/mesh/horizontalmesh.h"
#include "fvqual/mesh/layeredmesh.h"
#include "fvqual/mesh/sigmaspec.h"
#include "fvqual/state/speciesregistry.h"
#include "fvqual/state/statestore.h"
#include "testmeshes.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

using FVQual::Hydro::InternalModeOptions;
using FVQual::Hydro::InternalModeSolver;
using FVQual::Kinetics::ReactionNetwork;
using FVQual::Mesh::HorizontalMesh;
using FVQual::Mesh::LayeredMesh;
using FVQual::Mesh::SigmaSpec;
using FVQual::State::SpeciesDefinition;
using FVQual::State::SpeciesRegistry;
using FVQual::State::StateStore;
namespace Testing = FVQual::Testing;

namespace {

/*!
 * \brief A small mesh with a species set, enough to integrate a network on.
 */
struct Box
{
    HorizontalMesh  horizontal;
    LayeredMesh     layered;
    SpeciesRegistry registry;
    StateStore      state;

    void build(int layers = 4)
    {
        std::string message;

        ASSERT_TRUE(horizontal.build(Testing::channelStrip(3, 300.0, 40.0), message))
            << message;

        for (int64_t f = 0; f < horizontal.faceCount(); ++f)
            horizontal.faceBed()[static_cast<size_t>(f)] = -10.0;

        SigmaSpec spec;
        spec.layerCount        = layers;
        spec.minLayerThickness = 0.0;

        ASSERT_TRUE(layered.build(horizontal, spec, 0.0, message)) << message;
    }

    int addSpecies(const std::string &id, double initial)
    {
        SpeciesDefinition definition;
        definition.id           = id;
        definition.units        = "g/m3";
        definition.initialValue = initial;

        std::string message;
        const int   index = registry.add(definition, message);

        EXPECT_GE(index, 0) << message;
        return index;
    }

    void allocate() { state.allocate(layered, registry); }

    void setUniform(int species, double value)
    {
        for (int64_t i = 0; i < layered.cellCount(); ++i)
            state.speciesAt(species, i) = value;
    }

    [[nodiscard]] double at(int species, int64_t cell) const
    {
        return state.speciesAt(species, cell);
    }

    [[nodiscard]] int64_t cells() const { return layered.cellCount(); }

    //! Kinetics::CellPosition flags, as the solver would supply them.
    [[nodiscard]] std::vector<unsigned char> positions() const
    {
        std::vector<unsigned char> flags(static_cast<size_t>(cells()),
                                         FVQual::Kinetics::CellInterior);

        for (int64_t c = 0; c < layered.columnCount(); ++c)
        {
            flags[static_cast<size_t>(layered.cell(c, 0))] |=
                FVQual::Kinetics::CellAtSurface;
            flags[static_cast<size_t>(layered.cell(c, layered.layerCount() - 1))] |=
                FVQual::Kinetics::CellAtBed;
        }

        return flags;
    }

    //! Whether \p flags mark a benthic cell. Not `flags != 0`: a surface cell
    //! carries a flag too, and conflating them would make every bed gate below
    //! pass on the top of the column as well.
    [[nodiscard]] static bool isBed(unsigned char flags)
    {
        return (flags & FVQual::Kinetics::CellAtBed) != 0;
    }

    [[nodiscard]] static bool isSurface(unsigned char flags)
    {
        return (flags & FVQual::Kinetics::CellAtSurface) != 0;
    }

    //! Thickness field, as the engine would supply it.
    [[nodiscard]] std::span<const double> thickness() const { return layered.thickness(); }
};

} // namespace

// ── Configuration ─────────────────────────────────────────────────────────

TEST(ReactionNetwork, MalformedConfigurationIsRefused)
{
    Box box;
    box.build();
    box.addSpecies("A", 1.0);

    ReactionNetwork network;
    std::string     message;

    // A rate law that is not a valid expression.
    EXPECT_FALSE(network.addRate("A", "0 - k *", message));
    EXPECT_FALSE(message.empty());

    // A species with no name.
    EXPECT_FALSE(network.addRate("", "0 - A", message));

    // Two laws for one species: ambiguous, not additive.
    ASSERT_TRUE(network.addRate("A", "0 - 0.1 * A", message)) << message;
    EXPECT_FALSE(network.addRate("A", "0 - 0.2 * A", message));

    // A duplicate constant.
    ASSERT_TRUE(network.addConstant("k", 0.1, message)) << message;
    EXPECT_FALSE(network.addConstant("k", 0.2, message));

    // Integrating before compiling is a programming error, not a silent no-op.
    box.allocate();
    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 1.0, message));
}

TEST(ReactionNetwork, AnUnresolvableNameIsCaughtAtCompileTime)
{
    // The failure this check exists for: `bind_variables` leaves an unknown
    // name unbound, and an unbound variable evaluates as zero. A typo would
    // otherwise turn "0 - kdecay * A" into "0", producing a conservative
    // tracer that the modeller believes is decaying.
    Box box;
    box.build();
    box.addSpecies("A", 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - kdecay * A", message)) << message;

    EXPECT_FALSE(network.compile(box.registry, message))
        << "an undefined constant was accepted";
    EXPECT_NE(message.find("kdecay"), std::string::npos) << message;

    // Declaring it resolves the network.
    ASSERT_TRUE(network.addConstant("kdecay", 0.15, message)) << message;
    EXPECT_TRUE(network.compile(box.registry, message)) << message;
}

TEST(ReactionNetwork, AHyphenatedSpeciesIsNotReadAsASubtraction)
{
    // With NO3 and N declared, "NO3-N" in a law reads NO3 - N and would run.
    Box box;
    box.build();
    box.addSpecies("NO3", 1.0);
    box.addSpecies("NO3-N", 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("N", 1.0, message)) << message;
    ASSERT_TRUE(network.addRate("NO3-N", "-0.1*NO3-N", message)) << message;

    EXPECT_FALSE(network.compile(box.registry, message)) << "NO3-N was read as NO3 - N";
    EXPECT_NE(message.find("'NO3-N'"), std::string::npos) << message;
    EXPECT_NE(message.find("subtraction"), std::string::npos) << message;
    EXPECT_NE(message.find("'NO3_N'"), std::string::npos) << message;
}

TEST(ReactionNetwork, AHyphenatedSpeciesInARateLawIsNamedInTheRefusal)
{
    // Without the neighbors the law is refused anyway; the message says why.
    Box box;
    box.build();
    box.addSpecies("NO3-N", 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("NO3-N", "-0.1*no3-n", message)) << message;

    EXPECT_FALSE(network.compile(box.registry, message));
    EXPECT_NE(message.find("subtraction"), std::string::npos) << message;
}

TEST(ReactionNetwork, AHyphenatedSpeciesMayStillBeATarget)
{
    // A law that produces a hyphenated species without reading it is legal.
    Box box;
    box.build();
    box.addSpecies("NH4", 1.0);
    box.addSpecies("NO3-N", 0.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("NO3-N", "0.1*NH4", message)) << message;
    EXPECT_TRUE(network.compile(box.registry, message)) << message;
}

TEST(ReactionNetwork, ARateLawForAnUnregisteredSpeciesIsRefused)
{
    Box box;
    box.build();
    box.addSpecies("A", 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("B", "0 - 0.1 * B", message)) << message;

    EXPECT_FALSE(network.compile(box.registry, message));
    EXPECT_NE(message.find('B'), std::string::npos) << message;
}

// ── Integration against closed forms ──────────────────────────────────────

TEST(ReactionNetwork, FirstOrderDecayMatchesItsClosedForm)
{
    constexpr double k  = 0.2;
    constexpr double c0 = 8.0;
    constexpr double dt = 300.0;

    Box box;
    box.build();
    const int a = box.addSpecies("A", c0);
    box.allocate();
    box.setUniform(a, c0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("k", k, message)) << message;
    ASSERT_TRUE(network.addRate("A", "0 - k * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    // Stepped repeatedly, as the solver will step it, so a splitting error
    // would accumulate rather than cancel.
    constexpr int steps = 8;

    for (int i = 0; i < steps; ++i)
    {
        ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message))
            << message;
    }

    const double exact = c0 * std::exp(-k * dt * steps);

    for (int64_t cell = 0; cell < box.cells(); ++cell)
    {
        EXPECT_NEAR(box.at(a, cell), exact, 1.0e-8 * c0)
            << "cell " << cell << " reached " << box.at(a, cell) << " against " << exact;
    }

    EXPECT_EQ(network.diagnostics().negativeCells, 0);
    EXPECT_EQ(network.diagnostics().unconvergedCells, 0);
}

TEST(ReactionNetwork, ASpeciesWithNoRateLawIsLeftAlone)
{
    // How a conservative tracer is expressed: by saying nothing about it. If
    // the network touched it, every inert constituent would need a "0" rate law
    // and forgetting one would be a silent decay.
    Box box;
    box.build();
    const int a     = box.addSpecies("A", 5.0);
    const int inert = box.addSpecies("Inert", 3.0);
    box.allocate();
    box.setUniform(a, 5.0);
    box.setUniform(inert, 3.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.5 * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;
    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), 100.0, message))
        << message;

    EXPECT_LT(box.at(a, 0), 5.0) << "the reacting species should have decayed";

    for (int64_t cell = 0; cell < box.cells(); ++cell)
        EXPECT_EQ(box.at(inert, cell), 3.0) << "the inert species moved";
}

// A rate that evaluates to NaN must fail the step: the error test compares
// false with NaN, and the NaN used to be accepted into the state.
TEST(ReactionNetwork, ANonFiniteRateFailsTheStepAndLeavesTheStateFinite)
{
    Box box;
    box.build();
    const int a = box.addSpecies("A", 1.0);
    box.allocate();
    box.setUniform(a, 1.0);

    ReactionNetwork network;
    std::string     message;
    ASSERT_TRUE(network.addRate("A", "(0 - 1) ^ 0.5", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 60.0, message));
    EXPECT_NE(message.find("non-finite rate"), std::string::npos) << message;
    EXPECT_NE(message.find("first: cell 0"), std::string::npos) << message;
    EXPECT_EQ(network.diagnostics().unconvergedCells, box.cells());
    for (int64_t cell = 0; cell < box.cells(); ++cell)
        EXPECT_TRUE(std::isfinite(box.at(a, cell))) << "cell " << cell;
}

// A network the adaptive integrator cannot carry across the interval left
// its cells unreacted and reported success; it must fail the step instead.
TEST(ReactionNetwork, ANetworkTooStiffToConvergeFailsTheStep)
{
    Box box;
    box.build();
    const int fast = box.addSpecies("Fast", 1.0);
    const int slow = box.addSpecies("Slow", 1.0);
    box.allocate();
    box.setUniform(fast, 1.0);
    box.setUniform(slow, 1.0);

    ReactionNetwork network;
    std::string     message;
    ASSERT_TRUE(network.addRate("Fast", "0 - 1e6 * Fast", message)) << message;
    ASSERT_TRUE(network.addRate("Slow", "0 - 0.1 * Slow", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 300.0, message));
    EXPECT_NE(message.find("did not reach the tolerance"), std::string::npos) << message;
    EXPECT_GT(network.diagnostics().unconvergedCells, 0);
}

TEST(ReactionNetwork, ARateLawMayDependOnAnotherSpecies)
{
    // Temperature is a transported species here, so Arrhenius dependence is
    // something the modeller writes rather than something the engine special
    // cases. This is the mechanism that makes that true.
    constexpr double k20   = 0.3;
    constexpr double theta = 1.047;
    constexpr double c0    = 6.0;
    constexpr double dt    = 200.0;

    Box box;
    box.build();
    const int a = box.addSpecies("A", c0);
    const int t = box.addSpecies("T", 25.0);
    box.allocate();
    box.setUniform(a, c0);
    box.setUniform(t, 25.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("k20", k20, message)) << message;
    ASSERT_TRUE(network.addConstant("theta", theta, message)) << message;
    ASSERT_TRUE(network.addRate("A", "0 - k20 * theta ^ (T - 20) * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;
    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message))
        << message;

    const double rate  = k20 * std::pow(theta, 25.0 - 20.0);
    const double exact = c0 * std::exp(-rate * dt);

    EXPECT_NEAR(box.at(a, 0), exact, 1.0e-8 * c0);

    // Temperature has no rate law, so it must be untouched — the dependence is
    // one-way.
    EXPECT_EQ(box.at(t, 0), 25.0);
}

// ── Conservation: a property of the network, not of the engine ─────────────

TEST(ReactionNetwork, AClosedNetworkConservesTheSumItWasWrittenToConserve)
{
    // A -> B -> C with the rate laws summing to zero. The invariant belongs to
    // the network's arithmetic, and the engine's job is only not to spoil it.
    constexpr double k1 = 0.02;
    constexpr double k2 = 0.008;
    constexpr double a0 = 10.0;

    Box box;
    box.build();
    const int a = box.addSpecies("A", a0);
    const int b = box.addSpecies("B", 0.0);
    const int c = box.addSpecies("C", 0.0);
    box.allocate();
    box.setUniform(a, a0);
    box.setUniform(b, 0.0);
    box.setUniform(c, 0.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("k1", k1, message)) << message;
    ASSERT_TRUE(network.addConstant("k2", k2, message)) << message;
    ASSERT_TRUE(network.addRate("A", "0 - k1 * A", message)) << message;
    ASSERT_TRUE(network.addRate("B", "k1 * A - k2 * B", message)) << message;
    ASSERT_TRUE(network.addRate("C", "k2 * B", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    constexpr double dt    = 60.0;
    constexpr int    steps = 20;

    for (int i = 0; i < steps; ++i)
    {
        ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message))
            << message;

        // Checked every step, not just at the end: a drift that cancels by
        // coincidence at the final time would otherwise pass.
        const double total = box.at(a, 0) + box.at(b, 0) + box.at(c, 0);

        EXPECT_NEAR(total, a0, 1.0e-9 * a0) << "after step " << i;
    }

    // And the trajectory is right, not merely conservative — a network that
    // moved nothing at all would also conserve.
    const double t      = dt * steps;
    const double exactA = a0 * std::exp(-k1 * t);
    const double exactB = a0 * k1 * (std::exp(-k1 * t) - std::exp(-k2 * t)) / (k2 - k1);

    EXPECT_NEAR(box.at(a, 0), exactA, 1.0e-7 * a0);
    EXPECT_NEAR(box.at(b, 0), exactB, 1.0e-7 * a0);
}

TEST(ReactionNetwork, AnOpenNetworkIsAllowedToLoseMass)
{
    // The counterpart, and the reason the engine does not police conservation.
    // Simple first-order decay to nothing is a perfectly ordinary model: BOD
    // exerted, a tracer lost to the sediment. If the engine "corrected" this it
    // would be refusing to run the model it was given.
    Box box;
    box.build();
    const int a = box.addSpecies("A", 4.0);
    box.allocate();
    box.setUniform(a, 4.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.01 * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;
    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), 600.0, message))
        << message;

    EXPECT_LT(box.at(a, 0), 4.0) << "the decay was suppressed";
    EXPECT_GT(box.at(a, 0), 0.0);
}

TEST(ReactionNetwork, AZeroOrderSinkGoesNegativeAndSaysSo)
{
    // A rate law that does not stop at zero will cross it. The engine does not
    // clamp: a clamp restores plausibility while destroying the mass balance,
    // and a modeller who cannot see it happening cannot fix the law that caused
    // it. What the engine owes is a report.
    Box box;
    box.build();
    const int a = box.addSpecies("A", 1.0);
    box.allocate();
    box.setUniform(a, 1.0);

    ReactionNetwork network;
    std::string     message;

    // Constant removal, independent of concentration — it runs straight past
    // zero.
    ASSERT_TRUE(network.addRate("A", "0 - 0.01", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;
    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), 500.0, message))
        << message;

    EXPECT_LT(box.at(a, 0), 0.0) << "expected this fixture to cross zero";

    EXPECT_LT(network.diagnostics().minimumValue, 0.0)
        << "the excursion was not reported";
    EXPECT_EQ(network.diagnostics().negativeCells, box.cells())
        << "every cell should have been counted";
}

// ── Reaction scope ────────────────────────────────────────────────────────

TEST(ReactionNetwork, ABedLawTouchesOnlyTheCellAgainstTheBed)
{
    Box box;
    box.build(/*layers=*/5);
    const int a = box.addSpecies("A", 4.0);
    box.allocate();
    box.setUniform(a, 4.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.5", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_TRUE(network.usesCellPosition());

    const std::vector<unsigned char> mask = box.positions();

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), 10.0, message,
                                 fields, mask))
        << message;

    for (int64_t cell = 0; cell < box.cells(); ++cell)
    {
        if (Box::isBed(mask[static_cast<size_t>(cell)]))
            EXPECT_LT(box.at(a, cell), 4.0) << "bed cell " << cell << " did not react";
        else
            EXPECT_EQ(box.at(a, cell), 4.0) << "cell " << cell << " is not on the bed";
    }
}

TEST(ReactionNetwork, AnArealBedFluxRemovesTheSameMassAtAnyLayerCount)
{
    // The gate the areal convention exists for. A sediment oxygen demand is a
    // property of the sediment surface, so the mass it removes per unit area
    // must not depend on how the water above it happens to be sliced.
    //
    // This is precisely what a missing thickness division breaks: read as a
    // concentration rate, the removed mass would be `rate * area * h` and would
    // fall by a factor of four when the layers are quartered.
    constexpr double flux    = 0.02; // g/m²/s
    constexpr double c0      = 50.0;
    constexpr double dt      = 60.0;
    constexpr double totalDepth = 20.0;

    double previousLoss = 0.0;

    for (int layers : {4, 8, 16})
    {
        Box box;

        // The Box helper fixes the bed at -10 m; build a column of the depth
        // this gate needs directly.
        std::string message;
        ASSERT_TRUE(box.horizontal.build(Testing::channelStrip(3, 300.0, 40.0), message))
            << message;

        for (int64_t f = 0; f < box.horizontal.faceCount(); ++f)
            box.horizontal.faceBed()[static_cast<size_t>(f)] = -totalDepth;

        SigmaSpec spec;
        spec.layerCount        = layers;
        spec.minLayerThickness = 0.0;

        ASSERT_TRUE(box.layered.build(box.horizontal, spec, 0.0, message)) << message;

        const int a = box.addSpecies("A", c0);
        box.allocate();
        box.setUniform(a, c0);

        ReactionNetwork network;

        ASSERT_TRUE(network.addRate("A", "0 - 0.02", FVQual::Kinetics::RateScope::Bed,
                                    message))
            << message;
        ASSERT_TRUE(network.compile(box.registry, message)) << message;

        FVQual::Kinetics::DerivedFields fields;
        fields.thickness = box.thickness();

        ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                     fields, box.positions()))
            << message;

        // Mass lost from the whole domain, and the plan area it was lost over.
        double lost = 0.0;
        double area = 0.0;

        for (int64_t cell = 0; cell < box.cells(); ++cell)
        {
            lost += (c0 - box.at(a, cell)) *
                    box.layered.cellVolume()[static_cast<size_t>(cell)];
        }

        for (int64_t c = 0; c < box.layered.columnCount(); ++c)
            area += box.horizontal.faceArea()[static_cast<size_t>(c)];

        const double perArea = lost / area;

        EXPECT_NEAR(perArea, flux * dt, 1.0e-8 * flux * dt)
            << layers << " layers removed " << perArea << " g/m²";

        if (previousLoss > 0.0)
            EXPECT_NEAR(perArea, previousLoss, 1.0e-8 * flux * dt);

        previousLoss = perArea;
    }
}

TEST(ReactionNetwork, WaterColumnAndBedLawsAddInTheBedCell)
{
    // A bed cell is part of the water column too, so both laws apply there. They
    // are summed into one derivative rather than applied in sequence — which is
    // testable, because the sum has a closed form and the sequential split does
    // not match it.
    //
    //   dC/dt = -k C - F/h   ⇒   C(t) = (C0 + F/(k h)) e^-kt - F/(k h)
    constexpr double k      = 0.01;
    constexpr double flux   = 0.05; // g/m²/s
    constexpr double c0     = 30.0;
    constexpr double dt     = 120.0;
    constexpr int    layers = 5;
    constexpr double h      = 10.0 / static_cast<double>(layers); // Box bed is -10 m

    Box box;
    box.build(layers);
    const int a = box.addSpecies("A", c0);
    box.allocate();
    box.setUniform(a, c0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("k", k, message)) << message;
    ASSERT_TRUE(network.addRate("A", "0 - k * A", message)) << message;
    ASSERT_TRUE(network.addRate("A", "0 - 0.05", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    // Two laws, one reacting species — the state vector must not have grown.
    EXPECT_EQ(network.rateCount(), 2);
    EXPECT_EQ(network.reactingCount(), 1);

    const std::vector<unsigned char> mask = box.positions();

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                 fields, mask))
        << message;

    const double sink       = flux / h;
    const double asymptote  = sink / k;
    const double bedExact   = (c0 + asymptote) * std::exp(-k * dt) - asymptote;
    const double waterExact = c0 * std::exp(-k * dt);

    for (int64_t cell = 0; cell < box.cells(); ++cell)
    {
        const double exact = Box::isBed(mask[static_cast<size_t>(cell)]) ? bedExact : waterExact;

        EXPECT_NEAR(box.at(a, cell), exact, 1.0e-8 * c0) << "cell " << cell;
    }

    // The two must be distinguishable, or the gate proves nothing about summing.
    EXPECT_LT(bedExact, 0.95 * waterExact);
}

TEST(ReactionNetwork, ABedLawIsNotEvaluatedAwayFromTheBed)
{
    // A robustness property rather than a second scope gate, and worth being
    // precise about which is which. A benthic rate law may be singular where it
    // does not apply — `1/A` at A = 0 — and evaluating it there must not damage
    // the cell. Two things prevent that: the scope check skips the law, and the
    // integrator declines a non-finite derivative rather than propagating it.
    // Ablating the scope check leaves the second in place, so this gate keeps
    // passing; the gates that give the scope check its teeth are the three
    // above. What this one pins is the outcome — no NaN, no disturbance —
    // regardless of which mechanism delivers it.
    Box box;
    box.build(/*layers=*/5);
    const int a = box.addSpecies("A", 0.0);
    box.allocate();

    const std::vector<unsigned char> mask = box.positions();

    // Zero away from the bed, where the rate law below would divide by it.
    for (int64_t cell = 0; cell < box.cells(); ++cell)
        box.state.speciesAt(a, cell) = Box::isBed(mask[static_cast<size_t>(cell)]) ? 10.0 : 0.0;

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.5 / A", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), 1.0, message,
                                 fields, mask))
        << message;

    for (int64_t cell = 0; cell < box.cells(); ++cell)
    {
        const double value = box.at(a, cell);

        ASSERT_FALSE(std::isnan(value)) << "cell " << cell << " went NaN";

        if (Box::isBed(mask[static_cast<size_t>(cell)]))
            EXPECT_LT(value, 10.0) << "bed cell " << cell << " did not react";
        else
            EXPECT_EQ(value, 0.0) << "cell " << cell << " was disturbed";
    }
}

TEST(ReactionNetwork, ASurfaceLawActsAtTheTopAndABedLawAtTheBottom)
{
    // The two areal scopes on one species, at opposite ends of the same column.
    // This is the shape every dissolved-oxygen model has: reaeration in, oxygen
    // demand out, and nothing but water column in between.
    constexpr double gain   = 0.3; // g/m²/s in at the surface
    constexpr double demand = 0.2; // g/m²/s out at the bed
    constexpr double c0     = 8.0;
    constexpr double dt     = 5.0;
    constexpr int    layers = 5;
    constexpr double h      = 10.0 / static_cast<double>(layers); // Box bed at -10 m

    Box box;
    box.build(layers);
    const int a = box.addSpecies("A", c0);
    box.allocate();
    box.setUniform(a, c0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0.3", FVQual::Kinetics::RateScope::Surface,
                                message))
        << message;
    ASSERT_TRUE(network.addRate("A", "0 - 0.2", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_TRUE(network.usesCellPosition());
    EXPECT_EQ(network.rateCount(), 2);
    EXPECT_EQ(network.reactingCount(), 1);

    const std::vector<unsigned char> mask = box.positions();

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                 fields, mask))
        << message;

    for (int64_t c = 0; c < box.layered.columnCount(); ++c)
    {
        for (int k = 0; k < layers; ++k)
        {
            const int64_t cell   = box.layered.cell(c, k);
            const double  actual = box.at(a, cell);

            if (k == 0)
            {
                // Both rates are constant, so the exact answer is linear.
                EXPECT_NEAR(actual, c0 + gain / h * dt, 1.0e-8 * c0)
                    << "surface cell of column " << c;
            }
            else if (k == layers - 1)
            {
                EXPECT_NEAR(actual, c0 - demand / h * dt, 1.0e-8 * c0)
                    << "bed cell of column " << c;
            }
            else
            {
                EXPECT_EQ(actual, c0) << "interior cell " << k << " was disturbed";
            }
        }
    }
}

TEST(ReactionNetwork, AOneLayerColumnIsBothSurfaceAndBed)
{
    // Not a degenerate case to be excluded — it is a shallow pond, where
    // reaeration and sediment demand genuinely act on the same water. The
    // position flags are a bit field precisely so this works rather than
    // forcing a choice between the two.
    constexpr double gain   = 0.5;
    constexpr double demand = 0.2;
    constexpr double c0     = 4.0;
    constexpr double dt     = 2.0;
    constexpr double h      = 10.0; // one layer over the Box's 10 m bed

    Box box;
    box.build(/*layers=*/1);
    const int a = box.addSpecies("A", c0);
    box.allocate();
    box.setUniform(a, c0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0.5", FVQual::Kinetics::RateScope::Surface,
                                message))
        << message;
    ASSERT_TRUE(network.addRate("A", "0 - 0.2", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    const std::vector<unsigned char> mask = box.positions();

    ASSERT_TRUE(Box::isBed(mask[0]));
    ASSERT_TRUE(Box::isSurface(mask[0]));

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                 fields, mask))
        << message;

    // Both act, and they sum.
    EXPECT_NEAR(box.at(a, 0), c0 + (gain - demand) / h * dt, 1.0e-8 * c0);
}

TEST(ReactionNetwork, ASurfaceFluxIsAlsoLayerCountInvariant)
{
    // The areal convention applies at the surface for the same reason it does
    // at the bed: gas exchange is a property of the water surface, so the mass
    // it delivers per unit area must not depend on how the column is sliced.
    constexpr double flux       = 0.04; // g/m²/s
    constexpr double c0         = 3.0;
    constexpr double dt         = 45.0;
    constexpr double totalDepth = 20.0;

    double previousGain = 0.0;

    for (int layers : {4, 8, 16})
    {
        Box box;

        std::string message;
        ASSERT_TRUE(box.horizontal.build(Testing::channelStrip(3, 300.0, 40.0), message))
            << message;

        for (int64_t f = 0; f < box.horizontal.faceCount(); ++f)
            box.horizontal.faceBed()[static_cast<size_t>(f)] = -totalDepth;

        SigmaSpec spec;
        spec.layerCount        = layers;
        spec.minLayerThickness = 0.0;

        ASSERT_TRUE(box.layered.build(box.horizontal, spec, 0.0, message)) << message;

        const int a = box.addSpecies("A", c0);
        box.allocate();
        box.setUniform(a, c0);

        ReactionNetwork network;

        ASSERT_TRUE(network.addRate("A", "0.04", FVQual::Kinetics::RateScope::Surface,
                                    message))
            << message;
        ASSERT_TRUE(network.compile(box.registry, message)) << message;

        FVQual::Kinetics::DerivedFields fields;
        fields.thickness = box.thickness();

        ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                     fields, box.positions()))
            << message;

        double gained = 0.0;
        double area   = 0.0;

        for (int64_t cell = 0; cell < box.cells(); ++cell)
        {
            gained += (box.at(a, cell) - c0) *
                      box.layered.cellVolume()[static_cast<size_t>(cell)];
        }

        for (int64_t c = 0; c < box.layered.columnCount(); ++c)
            area += box.horizontal.faceArea()[static_cast<size_t>(c)];

        const double perArea = gained / area;

        EXPECT_NEAR(perArea, flux * dt, 1.0e-8 * flux * dt)
            << layers << " layers gained " << perArea << " g/m²";

        if (previousGain > 0.0)
            EXPECT_NEAR(perArea, previousGain, 1.0e-8 * flux * dt);

        previousGain = perArea;
    }
}

TEST(ReactionNetwork, OneLawPerScopePerSpecies)
{
    Box box;
    box.build();
    box.addSpecies("A", 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.1 * A", message)) << message;

    // Same scope again: refused, as before.
    EXPECT_FALSE(network.addRate("A", "0 - 0.2 * A", message));
    EXPECT_FALSE(
        network.addRate("A", "0 - 0.2 * A", FVQual::Kinetics::RateScope::WaterColumn,
                        message));

    // A different scope is a different process, and is accepted.
    EXPECT_TRUE(network.addRate("A", "0 - 0.3", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    EXPECT_TRUE(network.addRate("A", "0.5", FVQual::Kinetics::RateScope::Surface,
                                message))
        << message;

    // But only once each.
    EXPECT_FALSE(network.addRate("A", "0 - 0.4", FVQual::Kinetics::RateScope::Bed,
                                 message));
    EXPECT_FALSE(network.addRate("A", "0.6", FVQual::Kinetics::RateScope::Surface,
                                 message));

    // One species, three processes, one integrated state slot.
    EXPECT_EQ(network.rateCount(), 3);
}

TEST(ReactionNetwork, ABedLawWithoutTheMaskOrThicknessIsRefused)
{
    Box box;
    box.build();
    box.addSpecies("A", 1.0);
    box.allocate();

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.5", FVQual::Kinetics::RateScope::Bed,
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    FVQual::Kinetics::DerivedFields fields;
    fields.thickness = box.thickness();

    // No mask: the network cannot tell which cells are benthic, and guessing
    // would apply a sediment flux to the whole column.
    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 1.0, message,
                                  fields));
    EXPECT_NE(message.find("bed"), std::string::npos) << message;

    // No thickness: the areal-to-volumetric conversion needs it, even though the
    // expression never names it.
    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 1.0, message,
                                  {}, box.positions()));
    EXPECT_NE(message.find("__THICKNESS__"), std::string::npos) << message;
}

// ── Through the full solver ───────────────────────────────────────────────

namespace {

/*!
 * \brief A closed stratified basin with a decaying tracer.
 *
 * Deliberately a *whole* model rather than the network in isolation: the
 * question the gates below ask is whether the split operator is placed
 * correctly in the step, and that cannot be answered without the step.
 */
struct Basin
{
    HorizontalMesh     horizontal;
    LayeredMesh        layered;
    SpeciesRegistry    registry;
    StateStore         state;
    InternalModeSolver solver;

    int temperature = -1;
    int dye         = -1;

    /*!
     * \brief Settable before build(), so a test can ask for a still column.
     *
     * The per-layer light gates need vertical mixing switched off: a neutrally
     * stratified column gets the *maximum* Pacanowski-Philander diffusivity,
     * which would blend the differential growth the gate is measuring.
     */
    InternalModeOptions options = [] {
        InternalModeOptions defaults;
        defaults.gravity         = 9.80665;
        defaults.manningN        = 0.0;
        defaults.cflNumber       = 0.5;
        defaults.surfaceHeatFlux = 0.0;
        return defaults;
    }();

    void suppressVerticalMixing()
    {
        options.neutralViscosity      = 0.0;
        options.backgroundViscosity   = 0.0;
        options.backgroundDiffusivity = 0.0;
        options.convectiveMixing      = 0.0;
    }

    //! \param front Initial temperature as a function of x — a step drives motion.
    template <typename TemperatureFunction, typename DyeFunction>
    void build(int columns, int layers, double length, double width, double depth,
               TemperatureFunction front, DyeFunction dyeField)
    {
        std::string message;

        ASSERT_TRUE(horizontal.build(Testing::channelStrip(columns, length, width),
                                     message))
            << message;

        for (int64_t f = 0; f < horizontal.faceCount(); ++f)
            horizontal.faceBed()[static_cast<size_t>(f)] = -depth;

        SigmaSpec spec;
        spec.layerCount        = layers;
        spec.minLayerThickness = 0.0;

        ASSERT_TRUE(layered.build(horizontal, spec, 0.0, message)) << message;

        ASSERT_GE(registry.addTemperature(10.0, message), 0) << message;
        temperature = registry.temperatureIndex();

        SpeciesDefinition definition;
        definition.id           = "DYE";
        definition.units        = "g/m3";
        definition.initialValue = 0.0;

        ASSERT_GE(registry.add(definition, message), 0) << message;
        dye = registry.indexOf("DYE");

        state.allocate(layered, registry);

        for (int64_t c = 0; c < layered.columnCount(); ++c)
        {
            const double x = horizontal.faceCentroidX()[static_cast<size_t>(c)];

            for (int k = 0; k < layered.layerCount(); ++k)
            {
                const int64_t cell = layered.cell(c, k);

                state.speciesAt(temperature, cell) = front(x);
                state.speciesAt(dye, cell)         = dyeField(x);
            }
        }

        ASSERT_TRUE(solver.initialize(layered, state, registry, options, message))
            << message;
    }

    [[nodiscard]] double peakSpeed() const
    {
        double peak = 0.0;

        for (int64_t i = 0; i < state.cellCount(); ++i)
        {
            peak = std::max(peak, std::hypot(state.u[static_cast<size_t>(i)],
                                             state.v[static_cast<size_t>(i)]));
        }

        return peak;
    }
};

//! A horizontally uniform field, whatever x is.
auto uniform(double value)
{
    return [value](double) { return value; };
}

} // namespace

TEST(ReactionNetworkSolver, AnUncompiledNetworkRefusesTheStepBeforeChangingAnything)
{
    // Two claims, and the second is the one that needs a fixture with motion in
    // it. Refusing is easy — the network itself refuses to integrate when it has
    // not been compiled. Refusing *before* the step does any work is the point:
    // otherwise the caller is handed an error alongside a state that has been
    // transported but not reacted, which is worse than either outcome alone.
    //
    // So the basin carries a temperature front. A step here demonstrably moves
    // water and dye, which means an unchanged state after the refusal is
    // evidence rather than a tautology.
    Basin basin;
    basin.build(20, 6, 200.0, 40.0, 10.0,
                [](double x) { return x < 100.0 ? 8.0 : 18.0; },
                [](double x) { return x < 100.0 ? 2.0 : 0.0; });

    std::string message;
    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "0 - 0.001 * DYE", message))
        << message;

    const std::vector<double> etaBefore = basin.state.eta;

    std::vector<double> dyeBefore;
    for (int64_t cell = 0; cell < basin.state.cellCount(); ++cell)
        dyeBefore.push_back(basin.state.speciesAt(basin.dye, cell));

    EXPECT_FALSE(basin.solver.step(10.0, message));
    EXPECT_FALSE(message.empty());

    EXPECT_EQ(basin.state.eta, etaBefore) << "the refused step moved the free surface";

    for (int64_t cell = 0; cell < basin.state.cellCount(); ++cell)
    {
        ASSERT_EQ(basin.state.speciesAt(basin.dye, cell),
                  dyeBefore[static_cast<size_t>(cell)])
            << "the refused step transported cell " << cell;
    }

    // Compiled, the same step runs — and does change things, which is what
    // makes the comparison above meaningful.
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;
    ASSERT_TRUE(basin.solver.step(10.0, message)) << message;

    EXPECT_NE(basin.state.eta, etaBefore) << "this fixture does not move; the "
                                             "unchanged-state check above proves nothing";
}

TEST(ReactionNetworkSolver, DecayThroughTheFullSolverMatchesItsClosedForm)
{
    // Unstratified and at rest, so transport moves nothing and the tracer's
    // trajectory is the reaction's alone. Any deviation from exp(-kt) is the
    // splitting or the placement, not the flow.
    constexpr double k     = 0.004;
    constexpr double c0    = 5.0;
    constexpr double dt    = 20.0;
    constexpr int    steps = 30;

    Basin basin;
    basin.build(6, 5, 300.0, 40.0, 12.0, uniform(12.0), uniform(c0));

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addConstant("k", k, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "0 - k * DYE", message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;

    for (int i = 0; i < steps; ++i)
        ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    const double exact = c0 * std::exp(-k * dt * steps);

    for (int64_t cell = 0; cell < basin.state.cellCount(); ++cell)
    {
        EXPECT_NEAR(basin.state.speciesAt(basin.dye, cell), exact, 1.0e-6 * c0)
            << "cell " << cell;
    }

    // The reactions were actually reached — without this the test above would
    // also pass on a step() that skipped them and a fixture with k = 0.
    EXPECT_GT(basin.solver.profile().reactions, 0)
        << "no time was spent in the reaction operator";

    // Temperature carries no rate law, so it must be exactly where it started.
    EXPECT_NEAR(basin.state.speciesAt(basin.temperature, 0), 12.0, 1.0e-9);
}

TEST(ReactionNetworkSolver, LinearDecayInAStirredBasinFollowsTheBulkLaw)
{
    // The gate that transport and reaction actually compose. For a linear rate
    // law, d/dt of the *volume integral* is -k times that integral no matter
    // what the flow does, because advection only rearranges. So the total mass
    // has a closed form even though no individual cell does — and a split that
    // double-counted or dropped a step would break it.
    constexpr double k = 0.003;

    Basin basin;

    // A temperature front drives a gravity current; the dye starts on one side
    // so it is genuinely advected rather than sitting still.
    basin.build(40, 10, 400.0, 40.0, 10.0,
                [](double x) { return x < 200.0 ? 8.0 : 18.0; },
                [](double x) { return x < 200.0 ? 4.0 : 0.0; });

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addConstant("k", k, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "0 - k * DYE", message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;

    const double initialMass = basin.solver.totalSpeciesMass(basin.dye);
    ASSERT_GT(initialMass, 0.0);

    constexpr double duration = 300.0;

    ASSERT_TRUE(basin.solver.advance(duration, message)) << message;

    // The fixture has to be stirring, or this gate degenerates into the
    // previous one.
    EXPECT_GT(basin.peakSpeed(), 0.01)
        << "the basin never moved; this is not a transport-reaction test";

    const double expected = initialMass * std::exp(-k * duration);
    const double mass     = basin.solver.totalSpeciesMass(basin.dye);

    EXPECT_NEAR(mass, expected, 1.0e-5 * initialMass)
        << "mass " << mass << " against " << expected;

    // And the dye did move. Measured as the mass that crossed into the
    // initially clean half, which starts at exactly zero — so any positive
    // value is transport and nothing else.
    //
    // The first version of this check asked for a positive concentration in
    // *every* cell, which failed: 300 s of a gravity current does not carry dye
    // 195 m to the far wall, so the far cells were legitimately still clean.
    // That was a wrong expectation about the fixture rather than a defect.
    double crossed = 0.0;

    for (int64_t c = 0; c < basin.layered.columnCount(); ++c)
    {
        if (basin.horizontal.faceCentroidX()[static_cast<size_t>(c)] < 200.0)
            continue;

        for (int k = 0; k < basin.layered.layerCount(); ++k)
        {
            const int64_t cell = basin.layered.cell(c, k);

            crossed += basin.state.speciesAt(basin.dye, cell) *
                       basin.layered.cellVolume()[static_cast<size_t>(cell)];
        }
    }

    EXPECT_GT(crossed, 1.0e-3 * mass)
        << "no dye crossed the front; the bulk law was satisfied by a still basin";
}

// ── Derived environmental fields ──────────────────────────────────────────

TEST(ReactionNetwork, AReferencedFieldThatWasNotSuppliedIsRefused)
{
    // The same discipline as an unbound name, one level up. An empty light
    // field would read as zero irradiance, which is not an error anyone
    // notices — it is a model in which photosynthesis quietly never happens.
    Box box;
    box.build();
    box.addSpecies("A", 1.0);
    box.allocate();

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.001 * __LIGHT__ * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_TRUE(network.usesLight());

    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 1.0, message));
    EXPECT_NE(message.find("__LIGHT__"), std::string::npos) << message;

    // Supplied, it runs.
    const std::vector<double> light(static_cast<size_t>(box.cells()), 200.0);

    FVQual::Kinetics::DerivedFields fields;
    fields.light = light;

    EXPECT_TRUE(network.integrate(box.registry, box.state, box.cells(), 1.0, message,
                                  fields))
        << message;

    // A field shorter than the mesh is refused too — it would be a stale array
    // from a different mesh, read past its end.
    const std::vector<double> tooShort(static_cast<size_t>(box.cells()) - 1, 200.0);

    fields.light = tooShort;

    EXPECT_FALSE(network.integrate(box.registry, box.state, box.cells(), 1.0, message,
                                  fields));
}

TEST(ReactionNetwork, AnUnusedFieldNeedNotBeSupplied)
{
    // The counterpart: a network that never mentions light must not demand it.
    Box box;
    box.build();
    box.addSpecies("A", 1.0);
    box.allocate();
    box.setUniform(0, 1.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("A", "0 - 0.001 * A", message)) << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    EXPECT_FALSE(network.usesLight());
    EXPECT_TRUE(network.integrate(box.registry, box.state, box.cells(), 1.0, message))
        << message;
}

TEST(ReactionNetwork, SpeciesDerivedFieldsAndConstantsCoexistInOneExpression)
{
    // The structural gate. The variable table is species, then the three
    // derived fields, then constants, and the constants moved when the derived
    // block was inserted between them. An off-by-three in that offset would
    // feed a rate law an irradiance where it expected a coefficient — a wrong
    // answer, not a crash, so it needs a test that names all three kinds at
    // once and checks the arithmetic.
    Box box;
    box.build();
    const int a = box.addSpecies("A", 2.0);
    const int b = box.addSpecies("B", 3.0);
    box.allocate();
    box.setUniform(a, 2.0);
    box.setUniform(b, 3.0);

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addConstant("k", 0.5, message)) << message;
    ASSERT_TRUE(network.addConstant("m", 7.0, message)) << message;

    // Every category, and the constants last so a shifted offset shows up.
    ASSERT_TRUE(network.addRate("A", "0 - k * A * B * __LIGHT__ / m / __THICKNESS__",
                                message))
        << message;
    ASSERT_TRUE(network.compile(box.registry, message)) << message;

    constexpr double irradiance = 400.0;
    constexpr double thickness  = 2.5;

    const std::vector<double> light(static_cast<size_t>(box.cells()), irradiance);
    const std::vector<double> thick(static_cast<size_t>(box.cells()), thickness);

    FVQual::Kinetics::DerivedFields fields;
    fields.light     = light;
    fields.thickness = thick;

    constexpr double dt = 0.01;

    ASSERT_TRUE(network.integrate(box.registry, box.state, box.cells(), dt, message,
                                 fields))
        << message;

    // B carries no rate law, so the coefficient multiplying A is constant and
    // the law is first-order with a closed form. The first version of this gate
    // compared against `A0 + rate * dt` instead, with a tolerance a thousand
    // times below that linearisation's own truncation error — it failed by
    // exactly `A0 c² dt²/2`, which was my arithmetic and not a defect.
    const double coefficient = 0.5 * 3.0 * irradiance / 7.0 / thickness;
    const double expected    = 2.0 * std::exp(-coefficient * dt);

    // The tolerance is the integrator's own: it is asked for 1e-8 relative
    // accuracy, so demanding better than that of it would be testing the
    // controller's luck rather than this table's layout. Measured error 1e-9.
    EXPECT_NEAR(box.at(a, 0), expected, 1.0e-8 * expected)
        << "coefficient " << coefficient;

    // The change is large, so a shifted table offset could not slip through as
    // a small discrepancy.
    EXPECT_LT(box.at(a, 0), 0.8 * 2.0);

    EXPECT_EQ(box.at(b, 0), 3.0) << "B has no rate law and must not have moved";
}

TEST(ReactionNetwork, ASpeciesNamedLikeADerivedFieldIsRefused)
{
    Box box;
    box.build();
    box.addSpecies("__LIGHT__", 1.0);
    box.allocate();

    ReactionNetwork network;
    std::string     message;

    ASSERT_TRUE(network.addRate("__LIGHT__", "0 - 0.1 * __LIGHT__", message)) << message;

    EXPECT_FALSE(network.compile(box.registry, message));
    EXPECT_NE(message.find("__LIGHT__"), std::string::npos) << message;
}

// Names bind without regard to case, so names differing only in case would
// let the first in the table take every reference: a constant k beside a
// species K bound k to the species.
TEST(ReactionNetwork, NamesThatDifferOnlyInCaseAreRefused)
{
    {
        Box box;
        box.build();
        box.addSpecies("K", 1.0);
        box.allocate();
        ReactionNetwork network;
        std::string     message;
        ASSERT_TRUE(network.addConstant("k", 0.5, message)) << message;
        ASSERT_TRUE(network.addRate("K", "0 - k * K", message)) << message;
        EXPECT_FALSE(network.compile(box.registry, message));
        EXPECT_NE(message.find("constant 'k' collides with 'K'"), std::string::npos) << message;
    }
    {
        Box box;
        box.build();
        box.addSpecies("Dye", 1.0);
        box.addSpecies("dye", 1.0);
        box.allocate();
        ReactionNetwork network;
        std::string     message;
        ASSERT_TRUE(network.addRate("Dye", "0 - 0.1 * Dye", message)) << message;
        EXPECT_FALSE(network.compile(box.registry, message));
        EXPECT_NE(message.find("differ only in case"), std::string::npos) << message;
    }
    {
        Box box;
        box.build();
        box.addSpecies("__light__", 1.0);
        box.allocate();
        ReactionNetwork network;
        std::string     message;
        ASSERT_TRUE(network.addRate("__light__", "0 - 0.1 * __light__", message)) << message;
        EXPECT_FALSE(network.compile(box.registry, message));
        EXPECT_NE(message.find("reserved derived-field name"), std::string::npos) << message;
    }
}

// A composition cannot set lightOptions(), so with meteorology on its net
// shortwave must be the light field's sun; the light field used to stay dark.
// The same basin lit by the meteorology alone and by the host passing the same
// net shortwave explicitly must agree to the bit.
TEST(ReactionNetworkSolver, MeteorologyShortwaveLightsTheKineticLightField)
{
    constexpr double shortwave = 400.0;
    constexpr double albedo    = 0.06;
    constexpr double c0        = 1.0;
    constexpr int    columns   = 4;
    constexpr int    layers    = 6;

    const auto grow = [&](bool hostSetsLight) {
        Basin basin;
        basin.suppressVerticalMixing();
        basin.build(columns, layers, 200.0, 40.0, 12.0, uniform(12.0), uniform(c0));

        basin.solver.lightOptions().surfaceAbsorption     = 0.0;
        basin.solver.lightOptions().backgroundAttenuation = 0.5;
        basin.solver.enableMeteorology();
        basin.solver.meteorology().shortwave.setUniform(shortwave);
        basin.solver.meteorology().albedo.setUniform(albedo);
        const std::vector<double> net(columns, (1.0 - albedo) * shortwave);
        if (hostSetsLight)
            basin.solver.lightOptions().incidentPerColumn = &net;

        std::string message;
        EXPECT_TRUE(basin.solver.reactions().addConstant("mu", 0.002, message)) << message;
        EXPECT_TRUE(basin.solver.reactions().addConstant("ks", 150.0, message)) << message;
        EXPECT_TRUE(basin.solver.reactions().addRate(
            "DYE", "mu * __LIGHT__ / (ks + __LIGHT__) * DYE", message))
            << message;
        EXPECT_TRUE(basin.solver.compileReactions(message)) << message;
        for (int i = 0; i < 20; ++i)
            EXPECT_TRUE(basin.solver.step(10.0, message)) << message;
        return basin.state.speciesAt(basin.dye, basin.layered.cell(0, 0));
    };

    const double byMeteorology = grow(false);
    const double byHost        = grow(true);
    EXPECT_GT(byMeteorology, 1.2 * c0) << "the meteorology's sun did not reach the light field";
    EXPECT_EQ(byMeteorology, byHost);
}

TEST(ReactionNetworkSolver, LightLimitedGrowthUsesEachLayersOwnIrradiance)
{
    // What the whole of F6.2a exists for. Growth is light-limited, light falls
    // off with depth, so each layer grows at its own rate — and every rate has a
    // closed form, because with no self-shading the irradiance is constant in
    // time.
    //
    // This also gates that the light reaching the kinetics is per-cell. A single
    // column-averaged scalar, or the surface value used everywhere, would pass a
    // "growth happened" check and fail this one.
    constexpr double incident   = 400.0;
    constexpr double kd         = 0.5;
    constexpr double halfSat    = 150.0; // W/m², the Monod half-saturation
    constexpr double muMax      = 0.002; // 1/s
    constexpr double c0         = 1.0;
    constexpr double totalDepth = 12.0;
    constexpr int    layers     = 6;
    constexpr double dt         = 10.0;
    constexpr int    steps      = 20;

    Basin basin;
    basin.suppressVerticalMixing();
    basin.build(4, layers, 200.0, 40.0, totalDepth, uniform(12.0), uniform(c0));

    basin.solver.lightOptions().incidentShortwave     = incident;
    basin.solver.lightOptions().surfaceAbsorption     = 0.0;
    basin.solver.lightOptions().backgroundAttenuation = kd;

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addConstant("mu", muMax, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addConstant("ks", halfSat, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addRate(
        "DYE", "mu * __LIGHT__ / (ks + __LIGHT__) * DYE", message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;

    for (int i = 0; i < steps; ++i)
        ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    const double h       = totalDepth / static_cast<double>(layers);
    const double tau     = kd * h;
    const double elapsed = dt * steps;

    double previous = 0.0;

    for (int k = 0; k < layers; ++k)
    {
        // The layer-mean irradiance, recomputed here from Beer-Lambert rather
        // than read back from the light field, so the two are independent.
        const double top        = incident * std::exp(-kd * static_cast<double>(k) * h);
        const double irradiance = top * (1.0 - std::exp(-tau)) / tau;

        const double rate  = muMax * irradiance / (halfSat + irradiance);
        const double exact = c0 * std::exp(rate * elapsed);

        const double actual = basin.state.speciesAt(basin.dye, basin.layered.cell(0, k));

        EXPECT_NEAR(actual, exact, 1.0e-6 * exact) << "layer " << k;

        // Strictly decreasing with depth. Without this the gate would pass on a
        // uniform field that happened to match the mean.
        if (k > 0)
            EXPECT_LT(actual, previous) << "layer " << k << " grew as fast as the one above";

        previous = actual;
    }

    // And the spread is large, so "each layer its own rate" is a real claim
    // here rather than a distinction within the tolerance.
    const double top    = basin.state.speciesAt(basin.dye, basin.layered.cell(0, 0));
    const double bottom = basin.state.speciesAt(basin.dye, basin.layered.cell(0, layers - 1));

    EXPECT_GT(top / bottom, 1.2) << "top " << top << " bottom " << bottom;
}

TEST(ReactionNetworkSolver, DepthAndThicknessComeFromTheMesh)
{
    // Both are read straight from the geometry, so the gate is that the values a
    // rate law sees are the ones the mesh holds — depth positive downward from
    // the moving surface, thickness the cell's own.
    constexpr double totalDepth = 20.0;
    constexpr int    layers     = 5;
    constexpr double dt         = 1.0e-3;

    Basin basin;
    basin.suppressVerticalMixing();
    basin.build(4, layers, 200.0, 40.0, totalDepth, uniform(12.0), uniform(0.0));

    std::string message;

    // The ratio, not the product: multiplication is commutative, so a rate law
    // written as `__DEPTH__ * __THICKNESS__` would pass this gate with the two
    // fields wired to each other's slots. Dividing makes the swap visible.
    //
    // depth/thickness at the centre of layer k is exactly k + 1/2, which is also
    // a different value in every layer and zero in none.
    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "__DEPTH__ / __THICKNESS__",
                                                 message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;
    ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    for (int k = 0; k < layers; ++k)
    {
        const double expected = (static_cast<double>(k) + 0.5) * dt;

        EXPECT_NEAR(basin.state.speciesAt(basin.dye, basin.layered.cell(0, k)), expected,
                    1.0e-9 * expected)
            << "layer " << k;
    }
}

TEST(ReactionNetworkSolver, TheSolverPutsSurfaceExchangeAtTheShallowestCell)
{
    // The mirror of the benthic wiring gate, and checked against depth for the
    // same reason: layer 0 being the surface is a convention, and a gate written
    // against the index would agree with a mask that had it backwards.
    constexpr double flux       = 0.2; // g/m²/s
    constexpr double c0         = 5.0;
    constexpr double totalDepth = 15.0;
    constexpr int    layers     = 5;
    constexpr double dt         = 20.0;

    Basin basin;
    basin.suppressVerticalMixing();
    basin.build(4, layers, 200.0, 40.0, totalDepth, uniform(12.0), uniform(c0));

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "0.2",
                                                 FVQual::Kinetics::RateScope::Surface,
                                                 message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;
    ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    for (int64_t c = 0; c < basin.layered.columnCount(); ++c)
    {
        int    reacted        = -1;
        double shallowest     = 1.0e30;
        int    shallowestLayer = -1;

        for (int k = 0; k < layers; ++k)
        {
            const int64_t cell  = basin.layered.cell(c, k);
            const double  value = basin.state.speciesAt(basin.dye, cell);
            const double  depth =
                -0.5 * (basin.layered.z(c, k) + basin.layered.z(c, k + 1));

            if (depth < shallowest)
            {
                shallowest      = depth;
                shallowestLayer = k;
            }

            if (std::abs(value - c0) > 1.0e-6 * c0)
            {
                EXPECT_EQ(reacted, -1) << "more than one cell reacted in column " << c;
                reacted = k;
            }
        }

        EXPECT_EQ(reacted, shallowestLayer)
            << "column " << c << ": exchange landed at layer " << reacted
            << " but the surface is layer " << shallowestLayer;
    }

    const double h = totalDepth / static_cast<double>(layers);

    EXPECT_NEAR(basin.state.speciesAt(basin.dye, basin.layered.cell(0, 0)),
                c0 + flux / h * dt, 1.0e-8 * c0);
}

TEST(ReactionNetworkSolver, TheSolverPutsTheBenthicFluxAtTheDeepestCell)
{
    // The network is told which cells are benthic; this checks the solver tells
    // it the truth. Written against depth rather than against a layer index, so
    // a mask that marked the surface layer — the plausible way to get this
    // wrong, since layer 0 is the surface here — fails rather than passing on a
    // convention that happens to agree.
    constexpr double flux       = 0.1; // g/m²/s
    constexpr double c0         = 20.0;
    constexpr double totalDepth = 15.0;
    constexpr int    layers     = 5;
    constexpr double dt         = 30.0;

    Basin basin;
    basin.suppressVerticalMixing();
    basin.build(4, layers, 200.0, 40.0, totalDepth, uniform(12.0), uniform(c0));

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addRate("DYE", "0 - 0.1",
                                                 FVQual::Kinetics::RateScope::Bed,
                                                 message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;
    ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    // Exactly one cell per column moved, and it is the deepest one.
    for (int64_t c = 0; c < basin.layered.columnCount(); ++c)
    {
        int    reacted = -1;
        double deepest = -1.0;
        int    deepestLayer = -1;

        for (int k = 0; k < layers; ++k)
        {
            const int64_t cell  = basin.layered.cell(c, k);
            const double  value = basin.state.speciesAt(basin.dye, cell);
            const double  depth = -0.5 * (basin.layered.z(c, k) + basin.layered.z(c, k + 1));

            if (depth > deepest)
            {
                deepest      = depth;
                deepestLayer = k;
            }

            // A tolerance, not an exact comparison: the free surface and the
            // sigma remap move every cell by a few parts in 1e16 even in a
            // basin at rest, and an exact `!=` reads that as a reaction. The
            // benthic flux changes its cell by 5%, so the two are never close.
            if (std::abs(value - c0) > 1.0e-6 * c0)
            {
                EXPECT_EQ(reacted, -1) << "more than one cell reacted in column " << c;
                reacted = k;
            }
            else
            {
                EXPECT_NEAR(value, c0, 1.0e-10 * c0)
                    << "column " << c << " layer " << k << " drifted more than round-off";
            }
        }

        EXPECT_EQ(reacted, deepestLayer)
            << "column " << c << ": the flux landed at layer " << reacted
            << " but the bed is layer " << deepestLayer;
    }

    // And the amount is the areal flux over the bed cell's thickness.
    const double h        = totalDepth / static_cast<double>(layers);
    const double expected = c0 - flux / h * dt;

    EXPECT_NEAR(basin.state.speciesAt(basin.dye, basin.layered.cell(0, layers - 1)),
                expected, 1.0e-8 * c0);
}

TEST(ReactionNetworkSolver, TemperatureIsAddressableByItsRegistryId)
{
    // Backs the header's claim that temperature is not a special case. It is
    // registered under a reserved id, and that id has to be usable in a rate
    // law or Arrhenius dependence would need engine support after all.
    constexpr double k20   = 0.01;
    constexpr double theta = 1.047;
    constexpr double water = 24.0;
    constexpr double c0    = 2.0;
    constexpr double dt    = 25.0;
    constexpr int    steps = 12;

    Basin basin;
    basin.build(4, 4, 200.0, 40.0, 10.0, uniform(water), uniform(c0));

    std::string message;

    ASSERT_TRUE(basin.solver.reactions().addConstant("k20", k20, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addConstant("theta", theta, message)) << message;
    ASSERT_TRUE(basin.solver.reactions().addRate(
        "DYE", "0 - k20 * theta ^ (__TEMPERATURE__ - 20) * DYE", message))
        << message;
    ASSERT_TRUE(basin.solver.compileReactions(message)) << message;

    for (int i = 0; i < steps; ++i)
        ASSERT_TRUE(basin.solver.step(dt, message)) << message;

    const double rate  = k20 * std::pow(theta, water - 20.0);
    const double exact = c0 * std::exp(-rate * dt * steps);

    EXPECT_NEAR(basin.state.speciesAt(basin.dye, 0), exact, 1.0e-6 * c0);

    // The rate must be the warm one, not the 20 °C one — otherwise the
    // temperature term could be silently evaluating as zero.
    const double atTwenty = c0 * std::exp(-k20 * dt * steps);

    EXPECT_LT(basin.state.speciesAt(basin.dye, 0), atTwenty)
        << "the temperature dependence had no effect";
}

TEST(ReactionNetwork, InvalidInterfaceFactorsAreRefusedBeforeStateChanges)
{
    Box box; ASSERT_NO_FATAL_FAILURE(box.build(2));
    box.addSpecies("A",1); box.allocate();
    std::string message;
    ReactionNetwork network;
    ASSERT_TRUE(network.addRate("A","0.1",FVQual::Kinetics::RateScope::Surface,message));
    ASSERT_TRUE(network.compile(box.registry,message));
    FVQual::Kinetics::DerivedFields fields; fields.thickness=box.thickness();
    const auto before=box.state.species;
    std::vector<double> factor(1,1);
    fields.surfaceAreaPerVolume=factor;
    EXPECT_FALSE(network.integrate(box.registry,box.state,box.cells(),1,message,fields,box.positions()));
    EXPECT_EQ(box.state.species,before);
    factor.resize(box.cells(),1);
    for (double invalid : {-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        factor[0]=invalid; fields.surfaceAreaPerVolume=factor;
        EXPECT_FALSE(network.integrate(box.registry,box.state,box.cells(),1,message,fields,box.positions()));
        EXPECT_EQ(box.state.species,before);
    }
}

TEST(ReactionNetwork, AStoredBenthicInventoryCannotReactAtTheAtmosphere)
{
    SpeciesRegistry registry; SpeciesDefinition sediment;
    sediment.id="sediment"; sediment.units="kg/m2";
    sediment.kind=FVQual::State::SpeciesKind::MsxBenthic;
    std::string message; ASSERT_GE(registry.add(sediment,message),0);
    ReactionNetwork network;
    ASSERT_TRUE(network.addRate("sediment","0.1",FVQual::Kinetics::RateScope::Surface,message));
    EXPECT_FALSE(network.compile(registry,message));
    EXPECT_NE(message.find("benthic"),std::string::npos);
}
