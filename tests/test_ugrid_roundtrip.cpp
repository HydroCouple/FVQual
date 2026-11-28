// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin

/*!
 * \file  test_ugrid_roundtrip.cpp
 * \brief Verifies that what LayeredUgridWriter writes, UgridReader reads back
 *        — the F1.2/F1.4 acceptance check.
 *
 * Artifacts land in tests/output/ so a failed run can be opened in xugrid,
 * ncdump, or QGIS rather than vanishing with a temporary directory.
 */

#include "fvqual/io/layeredugridwriter.h"
#include "fvqual/io/ugridreader.h"
#include "fvqual/mesh/layeredmesh.h"
#include "fvqual/state/statestore.h"
#include "testmeshes.h"

#include <gtest/gtest.h>

#include <filesystem>

#ifdef FVQual_HAVE_NETCDF
#include "hydrocouplesdk/io/iolibrarylock.h"
#include "hydrocouplesdk/io/netcdfugridwriter.h"
#include "hydrocouplesdk/io/resultreader.h"

#include <atomic>
#include <chrono>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#endif

using FVQual::IO::LayeredUgridMetadata;
using FVQual::IO::LayeredUgridWriter;
using FVQual::IO::UgridReader;
using FVQual::Mesh::HorizontalMesh;
using FVQual::Mesh::LayeredMesh;
using FVQual::Mesh::SigmaSpec;
using FVQual::State::SpeciesRegistry;
using FVQual::State::StateStore;
namespace SDKIO   = HydroCouple::SDK::IO;
namespace Testing = FVQual::Testing;

namespace {

std::filesystem::path outputPath(const std::string &filename)
{
    const std::filesystem::path directory{FVQual_TEST_OUTPUT_DIR};
    std::error_code             ec;
    std::filesystem::create_directories(directory, ec);
    return directory / filename;
}

} // namespace

TEST(LayeredUgridWriter, ReportsAvailabilityConsistently)
{
#ifdef FVQual_HAVE_NETCDF
    EXPECT_TRUE(LayeredUgridWriter::available());
    EXPECT_TRUE(UgridReader::available());
#else
    EXPECT_FALSE(LayeredUgridWriter::available());
    EXPECT_FALSE(UgridReader::available());
#endif
}

TEST(LayeredUgridWriter, WithoutNetCDFTheFailureIsExplained)
{
#ifdef FVQual_HAVE_NETCDF
    GTEST_SKIP() << "build has NetCDF enabled";
#else
    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = {0.0, 0.5, 1.0};
    vertical.bedElevation    = {-10.0};

    LayeredUgridWriter writer(outputPath("unused.nc"), Testing::unitTriangle(), vertical);

    EXPECT_NE(writer.initialize(), 0);
    EXPECT_NE(writer.errorMessage().find("NetCDF"), std::string::npos)
        << writer.errorMessage();

    SDKIO::MeshDefinition mesh;
    std::string           message;
    EXPECT_FALSE(UgridReader::read(outputPath("unused.nc"), mesh, message));
    EXPECT_NE(message.find("NetCDF"), std::string::npos) << message;
#endif
}

#ifdef FVQual_HAVE_NETCDF

TEST(LayeredUgridWriter, RejectsAMissingSurfaceField)
{
    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = {0.0, 0.5, 1.0};
    vertical.bedElevation    = {-10.0, -10.0};

    LayeredUgridWriter writer(outputPath("no_surface.nc"), Testing::twoTriangleSquare(),
                              vertical);
    writer.addLayeredField("temperature", "degC");

    // The CF sigma formula needs eta; refusing early beats writing a file
    // whose vertical coordinate cannot be reconstructed.
    EXPECT_NE(writer.initialize(), 0);
    EXPECT_NE(writer.errorMessage().find("free-surface"), std::string::npos)
        << writer.errorMessage();
}

TEST(LayeredUgridWriter, RoundTripsMeshAndFields)
{
    // ── Build a small layered model state ─────────────────────────────────
    auto definition = Testing::quadPlusTriangle();
    definition.nodeZ.assign(definition.nodeX.size(), -15.0);

    HorizontalMesh horizontal;
    std::string    message;
    ASSERT_TRUE(horizontal.build(definition, message)) << message;

    SigmaSpec spec;
    spec.layerCount        = 4;
    spec.minLayerThickness = 0.0;

    LayeredMesh layered;
    ASSERT_TRUE(layered.build(horizontal, spec, 0.5, message)) << message;

    SpeciesRegistry registry;
    const int       temperature = registry.addTemperature(14.0, message);
    ASSERT_GE(temperature, 0) << message;

    StateStore state;
    state.allocate(layered, registry);

    // ── Write two time levels ─────────────────────────────────────────────
    const std::filesystem::path path = outputPath("layered_roundtrip.nc");

    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = layered.sigmaInterfaces();
    vertical.bedElevation    = horizontal.faceBed();

    {
        LayeredUgridWriter writer(path, definition, vertical);
        writer.addColumnField("eta", "m", "sea_surface_height_above_geoid");
        writer.addLayeredField("temperature", "degC", "sea_water_temperature");

        ASSERT_EQ(writer.initialize(), 0) << writer.errorMessage();

        // Julian days, the SDK's convention: 2026-05-01 00:00 UTC and a day later.
        for (int step = 0; step < 2; ++step)
        {
            SDKIO::Snapshot snapshot(2461161.5 + step);
            snapshot.addField(state.columnSlice("eta", state.eta));
            snapshot.addField(
                state.layeredSlice("temperature", state.speciesBlock(temperature)));

            ASSERT_EQ(writer.write(snapshot), 0) << writer.errorMessage();
        }

        ASSERT_EQ(writer.finalize(), 0) << writer.errorMessage();

        const auto catalog = writer.catalog();
        ASSERT_EQ(catalog.size(), 2u);
        EXPECT_EQ(catalog[1].itemId, "temperature");
        ASSERT_EQ(catalog[1].shape.size(), 3u);
        EXPECT_EQ(catalog[1].shape[0], 2);  // two time levels
        EXPECT_EQ(catalog[1].shape[2], 4);  // four layers
        EXPECT_EQ(catalog[1].format, "netcdf_ugrid");
    }

    ASSERT_TRUE(std::filesystem::exists(path));

    // ── Read the times back ───────────────────────────────────────────────
    // The axis holds modified Julian days under CF units; the SDK reader
    // returns the Julian days the snapshots carried, exactly. Julian days
    // stored under those units would come back 2400000.5 days late.
    {
        auto reader = SDKIO::createResultReader("netcdf_ugrid", message);
        ASSERT_TRUE(reader) << message;
        ASSERT_TRUE(reader->open(path, message)) << message;
        SDKIO::ResultEntry entry;
        entry.itemId = "temperature";
        std::vector<double> times;
        ASSERT_TRUE(reader->readTimes(entry, times, message)) << message;
        ASSERT_EQ(times.size(), 2u);
        EXPECT_EQ(times[0], 2461161.5);
        EXPECT_EQ(times[1], 2461162.5);
    }

    // ── Read the mesh back ────────────────────────────────────────────────
    SDKIO::MeshDefinition readBack;
    ASSERT_TRUE(UgridReader::read(path, readBack, message)) << message;

    EXPECT_EQ(readBack.nodeCount(), definition.nodeCount());
    EXPECT_EQ(readBack.faceCount(), definition.faceCount());
    EXPECT_EQ(readBack.faceNodes, definition.faceNodes);
    EXPECT_EQ(readBack.faceNodeOffsets, definition.faceNodeOffsets);

    for (int64_t n = 0; n < readBack.nodeCount(); ++n)
    {
        EXPECT_DOUBLE_EQ(readBack.nodeX[static_cast<size_t>(n)],
                         definition.nodeX[static_cast<size_t>(n)]);
        EXPECT_DOUBLE_EQ(readBack.nodeY[static_cast<size_t>(n)],
                         definition.nodeY[static_cast<size_t>(n)]);
    }

    // The mixed tri-quad case is the one that exercises fill-value padding:
    // the quad keeps 4 nodes and the triangle 3, not 4 with a stray entry.
    EXPECT_EQ(readBack.faceNodeOffsets[1] - readBack.faceNodeOffsets[0], 4);
    EXPECT_EQ(readBack.faceNodeOffsets[2] - readBack.faceNodeOffsets[1], 3);

    // Bathymetry must survive the trip, or the file is a results archive
    // rather than a model input and FVQual cannot re-read its own output.
    ASSERT_EQ(readBack.nodeZ.size(), definition.nodeZ.size());
    for (size_t n = 0; n < readBack.nodeZ.size(); ++n)
        EXPECT_DOUBLE_EQ(readBack.nodeZ[n], definition.nodeZ[n]);

    // A rebuilt mesh must be usable, not merely readable: the full pipeline
    // has to run again off the file alone.
    HorizontalMesh rebuilt;
    ASSERT_TRUE(rebuilt.build(readBack, message)) << message;
    EXPECT_DOUBLE_EQ(rebuilt.totalArea(), horizontal.totalArea());

    LayeredMesh relayered;
    ASSERT_TRUE(relayered.build(rebuilt, spec, 0.5, message)) << message;
    EXPECT_EQ(relayered.cellCount(), layered.cellCount());
    EXPECT_NEAR(relayered.totalVolume(), layered.totalVolume(), 1e-9);
}

TEST(LayeredUgridWriter, RejectsMisSizedSnapshotFields)
{
    auto definition = Testing::twoTriangleSquare();
    definition.nodeZ.assign(definition.nodeX.size(), -5.0);

    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = {0.0, 0.5, 1.0};
    vertical.bedElevation    = {-5.0, -5.0};

    LayeredUgridWriter writer(outputPath("mis_sized.nc"), definition, vertical);
    writer.addColumnField("eta", "m");

    ASSERT_EQ(writer.initialize(), 0) << writer.errorMessage();

    SDKIO::FieldSlice wrong;
    wrong.itemId = "eta";
    wrong.kind   = HydroCouple::DataKind::Float64;
    wrong.shape  = {5}; // mesh has 2 faces
    wrong.data.resize(5 * sizeof(double));

    SDKIO::Snapshot snapshot(0.0);
    snapshot.addField(std::move(wrong));

    EXPECT_NE(writer.write(snapshot), 0);
    EXPECT_NE(writer.errorMessage().find("expected"), std::string::npos)
        << writer.errorMessage();

    EXPECT_EQ(writer.finalize(), 0);
}


/*!
 * Runs \p call on another thread while this one holds the SDK's IO library
 * lock, and succeeds when the call waited for the lock and then finished.
 * A writer entry point that skipped the lock would finish during the hold.
 */
static ::testing::AssertionResult waitsForTheSdkLock(const std::function<void()> &call)
{
    using namespace std::chrono_literals;
    std::unique_lock<std::recursive_mutex> held(HydroCouple::SDK::IO::ioLibraryMutex());
    std::atomic<bool> finished{false};
    std::thread       worker([&] {
        call();
        finished = true;
    });
    std::this_thread::sleep_for(200ms);
    const bool waited = !finished.load();
    held.unlock();
    worker.join();
    if (!waited)
        return ::testing::AssertionFailure() << "finished while the SDK IO lock was held";
    return ::testing::AssertionSuccess();
}

// Components share one NetCDF per process with the SDK, so FVQual's writer
// must serialize through the same lock the SDK's own writers and readers use.
TEST(LayeredUgridWriter, HoldsTheSdkIoLibraryLockForEachCall)
{
    auto definition = Testing::quadPlusTriangle();
    definition.nodeZ.assign(definition.nodeX.size(), -15.0);

    HorizontalMesh horizontal;
    std::string    message;
    ASSERT_TRUE(horizontal.build(definition, message)) << message;

    SigmaSpec spec;
    spec.layerCount        = 2;
    spec.minLayerThickness = 0.0;
    LayeredMesh layered;
    ASSERT_TRUE(layered.build(horizontal, spec, 0.5, message)) << message;

    SpeciesRegistry registry;
    const int       temperature = registry.addTemperature(14.0, message);
    ASSERT_GE(temperature, 0) << message;
    StateStore state;
    state.allocate(layered, registry);

    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = layered.sigmaInterfaces();
    vertical.bedElevation    = horizontal.faceBed();

    const std::filesystem::path path = outputPath("layered_lock.nc");
    auto writer = std::make_unique<LayeredUgridWriter>(path, definition, vertical);
    writer->addColumnField("eta", "m");
    writer->addLayeredField("temperature", "degC");

    int code = -1;
    EXPECT_TRUE(waitsForTheSdkLock([&] { code = writer->initialize(); })) << "initialize()";
    ASSERT_EQ(code, 0) << writer->errorMessage();

    SDKIO::Snapshot snapshot(0.0);
    snapshot.addField(state.columnSlice("eta", state.eta));
    snapshot.addField(state.layeredSlice("temperature", state.speciesBlock(temperature)));
    code = -1;
    EXPECT_TRUE(waitsForTheSdkLock([&] { code = writer->write(snapshot); })) << "write()";
    EXPECT_EQ(code, 0) << writer->errorMessage();

    code = -1;
    EXPECT_TRUE(waitsForTheSdkLock([&] { code = writer->finalize(); })) << "finalize()";
    EXPECT_EQ(code, 0) << writer->errorMessage();

    // A writer destroyed while still open closes the file under the lock too.
    auto open = std::make_unique<LayeredUgridWriter>(outputPath("layered_lock_open.nc"),
                                                     definition, vertical);
    open->addColumnField("eta", "m");
    open->addLayeredField("temperature", "degC");
    ASSERT_EQ(open->initialize(), 0) << open->errorMessage();
    EXPECT_TRUE(waitsForTheSdkLock([&] { open.reset(); })) << "destructor";
}

// Components each hold their own files: two FVQual writers and an SDK writer
// write at once while a reader re-reads a finished file, all through the one
// NetCDF in the process. Every file must come back whole. Without the shared
// lock, NetCDF's and HDF5's unguarded globals corrupt or crash this.
TEST(LayeredUgridWriter, WritesAlongsideSdkWritersAndReadersOnOtherThreads)
{
    auto definition = Testing::quadPlusTriangle();
    definition.nodeZ.assign(definition.nodeX.size(), -15.0);

    HorizontalMesh horizontal;
    std::string    message;
    ASSERT_TRUE(horizontal.build(definition, message)) << message;

    SigmaSpec spec;
    spec.layerCount        = 3;
    spec.minLayerThickness = 0.0;
    LayeredMesh layered;
    ASSERT_TRUE(layered.build(horizontal, spec, 0.5, message)) << message;

    SpeciesRegistry registry;
    const int       temperature = registry.addTemperature(14.0, message);
    ASSERT_GE(temperature, 0) << message;
    StateStore state;
    state.allocate(layered, registry);

    LayeredUgridMetadata vertical;
    vertical.sigmaInterfaces = layered.sigmaInterfaces();
    vertical.bedElevation    = horizontal.faceBed();

    constexpr int    kLevels = 40;
    constexpr double kStart  = 2461161.5; // 2026-05-01 00:00 UTC, a Julian day

    // A finished file for the reader to re-read while the writers run.
    const std::filesystem::path finished = outputPath("concurrent_finished.nc");
    {
        LayeredUgridWriter writer(finished, definition, vertical);
        writer.addColumnField("eta", "m");
        writer.addLayeredField("temperature", "degC");
        ASSERT_EQ(writer.initialize(), 0) << writer.errorMessage();
        for (int level = 0; level < kLevels; ++level)
        {
            SDKIO::Snapshot snapshot(kStart + level);
            snapshot.addField(state.columnSlice("eta", state.eta));
            snapshot.addField(state.layeredSlice("temperature", state.speciesBlock(temperature)));
            ASSERT_EQ(writer.write(snapshot), 0) << writer.errorMessage();
        }
        ASSERT_EQ(writer.finalize(), 0) << writer.errorMessage();
    }

    std::atomic<int>         ready{0};
    std::atomic<bool>        writing{true};
    std::vector<std::string> failures(4);
    const auto startTogether = [&ready] {
        ready.fetch_add(1);
        while (ready.load() < 4)
            std::this_thread::yield();
    };

    const auto layeredWriter = [&](int slot, const std::filesystem::path &path) {
        startTogether();
        LayeredUgridWriter writer(path, definition, vertical);
        writer.addColumnField("eta", "m");
        writer.addLayeredField("temperature", "degC");
        if (writer.initialize() != 0)
            return void(failures[slot] = "initialize: " + writer.errorMessage());
        for (int level = 0; level < kLevels; ++level)
        {
            SDKIO::Snapshot snapshot(kStart + level);
            snapshot.addField(state.columnSlice("eta", state.eta));
            snapshot.addField(state.layeredSlice("temperature", state.speciesBlock(temperature)));
            if (writer.write(snapshot) != 0)
                return void(failures[slot] = "write: " + writer.errorMessage());
        }
        if (writer.finalize() != 0)
            failures[slot] = "finalize: " + writer.errorMessage();
    };

    const std::filesystem::path firstPath  = outputPath("concurrent_fvqual_a.nc");
    const std::filesystem::path secondPath = outputPath("concurrent_fvqual_b.nc");
    const std::filesystem::path sdkPath    = outputPath("concurrent_sdk.nc");

    std::thread first(layeredWriter, 0, firstPath);
    std::thread second(layeredWriter, 1, secondPath);
    std::thread sdk([&] {
        startTogether();
        SDKIO::NetCDFUGRIDWriter writer(sdkPath, definition);
        writer.addField("eta", SDKIO::MeshLocation::Face, "m");
        if (writer.initialize() != 0)
            return void(failures[2] = "initialize: " + writer.errorMessage());
        for (int level = 0; level < kLevels; ++level)
        {
            SDKIO::Snapshot snapshot(kStart + level);
            snapshot.addField(state.columnSlice("eta", state.eta));
            if (writer.write(snapshot) != 0)
                return void(failures[2] = "write: " + writer.errorMessage());
        }
        if (writer.finalize() != 0)
            failures[2] = "finalize: " + writer.errorMessage();
    });
    std::thread reader([&] {
        startTogether();
        int reads = 0;
        while (writing.load() || reads == 0)
        {
            std::string           text;
            SDKIO::MeshDefinition mesh;
            if (!UgridReader::read(finished, mesh, text))
                return void(failures[3] = "mesh read: " + text);
            auto results = SDKIO::createResultReader("netcdf_ugrid", text);
            if (!results || !results->open(finished, text))
                return void(failures[3] = "open: " + text);
            SDKIO::ResultEntry  entry;
            std::vector<double> times;
            entry.itemId = "temperature";
            if (!results->readTimes(entry, times, text) || times.size() != kLevels ||
                times.back() != kStart + kLevels - 1)
                return void(failures[3] = "times: " + text);
            ++reads;
        }
    });

    first.join();
    second.join();
    sdk.join();
    writing = false;
    reader.join();

    for (size_t slot = 0; slot < failures.size(); ++slot)
        EXPECT_TRUE(failures[slot].empty()) << "thread " << slot << ": " << failures[slot];

    // Every file written under contention reads back whole.
    for (const auto &path : {firstPath, secondPath, sdkPath})
    {
        SDKIO::MeshDefinition mesh;
        ASSERT_TRUE(UgridReader::read(path, mesh, message)) << path << ": " << message;
        EXPECT_EQ(mesh.faceNodes, definition.faceNodes) << path;

        auto results = SDKIO::createResultReader("netcdf_ugrid", message);
        ASSERT_TRUE(results) << message;
        ASSERT_TRUE(results->open(path, message)) << path << ": " << message;
        SDKIO::ResultEntry entry;
        entry.itemId = "eta";
        std::vector<double> times;
        ASSERT_TRUE(results->readTimes(entry, times, message)) << path << ": " << message;
        ASSERT_EQ(times.size(), static_cast<size_t>(kLevels)) << path;
        for (int level = 0; level < kLevels; ++level)
            EXPECT_EQ(times[static_cast<size_t>(level)], kStart + level) << path;
    }
}

#endif // FVQual_HAVE_NETCDF
