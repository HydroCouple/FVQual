// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin
//
// Gates for forcing from files: calendar text, the four series grammars, the
// `timeseries` section expanded into schedules and weather records, linear
// interpolation, sections read from files, and the calendar anchors.
#include "fvqual/component/fvqualcomponent.h"
#include "fvqual/forcing/operationsconfiguration.h"
#include "fvqual/forcing/seriesfile.h"
#include <gtest/gtest.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
using J = nlohmann::json;
using FVQual::Component::FVQualComponent;
using AT = HydroCouple::IArgument::ArgumentInputType;
using CS = HydroCouple::IModelComponent::ComponentStatus;
using namespace FVQual::Forcing;
namespace {
const double kEpoch = 2452153.5; // 2001-09-01 00:00 UTC
std::filesystem::path dir() {
    const auto d = std::filesystem::path(FVQual_TEST_OUTPUT_DIR) / "seriesfiles";
    std::filesystem::create_directories(d); return d;
}
std::string write(const std::string &name, const std::string &text) {
    const auto p = dir() / name; std::ofstream(p) << text; return p.string();
}
HydroCouple::IArgument *argument(FVQualComponent &c, const std::string &id) { for (auto *a : c.arguments()) if (a->id() == id) return a; return nullptr; }
void set(FVQualComponent &c, const std::string &id, const J &value) { std::string m; ASSERT_TRUE(argument(c, id)->initialize(value.dump(), AT::JSON, m)) << id << ": " << m; }
J wrap(const std::string &section, const J &value) { return {{"schema", "fvqual.operations/1.0"}, {"section", section}, {"value", value}}; }
double ledger(FVQualComponent &c, const std::string &name) { return processBudgetValues(c.solver(), c.registry()).at(name); }
void runToDone(FVQualComponent &c) {
    c.initialize(); ASSERT_EQ(c.status(), CS::Initialized) << (c.errors().empty() ? "" : c.errors().back().message);
    c.prepare(); ASSERT_NE(c.status(), CS::Failed) << (c.errors().empty() ? "" : c.errors().back().message);
    for (int i = 0; i < 100 && c.status() != CS::Done && c.status() != CS::Failed; ++i) c.update();
    ASSERT_EQ(c.status(), CS::Done) << (c.errors().empty() ? "" : c.errors().back().message);
}
Series load(const J &row, double duration, std::string &message, const std::string &base = dir().string()) {
    SeriesSpec spec; Series s;
    if (!readSeriesSpec(row, spec, message)) return s;
    loadSeries(spec, base, kEpoch, duration, s, message); return s;
}
} // namespace

TEST(SeriesFiles, CalendarTextReadsAsUtcJulianDays) {
    double jd = 0;
    ASSERT_TRUE(parseDateTime("09/01/2001 00:00:00", jd)); EXPECT_NEAR(jd, kEpoch, 1e-9);
    ASSERT_TRUE(parseDateTime("2001-09-01T00:00:00Z", jd)); EXPECT_NEAR(jd, kEpoch, 1e-9);
    ASSERT_TRUE(parseDateTime("2001-08-31 17:00:00-07:00", jd)); EXPECT_NEAR(jd, kEpoch, 1e-9);
    ASSERT_TRUE(parseDateTime("9/1/2001 6:30", jd)); EXPECT_NEAR(jd, kEpoch + 6.5 / 24, 1e-9);
    ASSERT_TRUE(parseDateTime("2001-09-01", jd)); EXPECT_NEAR(jd, kEpoch, 1e-9);
    EXPECT_FALSE(parseDateTime("244.5", jd)); EXPECT_FALSE(parseDateTime("2001/09/01", jd)); EXPECT_FALSE(parseDateTime("13/01/2001", jd));
}

TEST(SeriesFiles, CsvDatNptAndJsonLoadOnTheModelClock) {
    write("flow.csv", "datetime,flow_cms,temp\n09/01/2001 00:00:00,10,12\n09/01/2001 00:30:00,20,13\n09/01/2001 01:00:00,30,14\n");
    std::string m;
    Series q = load({{"id", "q"}, {"file", "flow.csv"}, {"column", "flow_cms"}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_EQ(q.times, (std::vector<double>{0, 1800, 3600})); EXPECT_EQ(q.values, (std::vector<double>{10, 20, 30}));
    EXPECT_DOUBLE_EQ(sampleSeries(q, 900), 15); EXPECT_DOUBLE_EQ(sampleSeries(q, -5), 10); EXPECT_DOUBLE_EQ(sampleSeries(q, 9999), 30);
    Series t = load({{"id", "t"}, {"file", "flow.csv"}, {"column", 2}, {"interpolation", "step"}, {"scale", 2}, {"offset", 1}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_EQ(t.values, (std::vector<double>{25, 27, 29})); EXPECT_DOUBLE_EQ(sampleSeries(t, 900), 25);
    load({{"id", "x"}, {"file", "flow.csv"}, {"column", "stage"}}, 3600, m); EXPECT_NE(m.find("column 'stage' not found (columns: flow_cms, temp)"), std::string::npos) << m;
    load({{"id", "x"}, {"file", "flow.csv"}, {"column", "3"}}, 3600, m); EXPECT_NE(m.find("outside 1 to 2"), std::string::npos) << m;
    load({{"id", "x"}, {"file", "missing.csv"}}, 3600, m); EXPECT_NE(m.find("cannot open 'missing.csv'"), std::string::npos) << m;
    load({{"id", "x"}, {"file", "flow.csv"}, {"typo", 1}}, 3600, m); EXPECT_EQ(m, "unknown timeseries field: typo");
    // A relative path resolves against the reference directory; an absolute one is used as given.
    Series abs = load({{"id", "q"}, {"file", (dir() / "flow.csv").string()}}, 3600, m, "/nowhere"); ASSERT_TRUE(m.empty()) << m; EXPECT_EQ(abs.values.front(), 10);

    write("release.dat", ";GCD release\n09/01/2001 00:00:00\t0.2\n09/01/2001 00:30:00\t0.3\n");
    load({{"id", "r"}, {"file", "release.dat"}}, 3600, m);
    EXPECT_NE(m.find("covers 0.000000 to 1800.000000 s on the model clock but the run needs 0 to 3600.000000 s"), std::string::npos) << m;
    Series r = load({{"id", "r"}, {"file", "release.dat"}, {"coverage", "clamp"}, {"interpolation", "step"}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_DOUBLE_EQ(sampleSeries(r, 3600), 0.3); EXPECT_DOUBLE_EQ(sampleSeries(r, 1799), 0.2);

    write("qin.npt", "Inflow\nSep 2001\n    JDAY    FLOW    TEMP\n    244.0   100.0   12.0\n    244.041666666667 110.0 13.0\n");
    Series n = load({{"id", "n"}, {"file", "qin.npt"}, {"column", "TEMP"}, {"time", {{"kind", "jday"}, {"year", 2001}}}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_EQ(n.times, (std::vector<double>{0, 3600})); EXPECT_EQ(n.values, (std::vector<double>{12, 13}));
    load({{"id", "n"}, {"file", "qin.npt"}}, 3600, m); EXPECT_NE(m.find("time.year is required"), std::string::npos) << m;

    // W2's 8-character fields may run together; the line is re-split on the fixed grid.
    write("cin.npt", "Constituents\nSep 2001\n    JDAY     TDS     PO4     NH4     NO3   CBOD1   CBOD2\n    244.    569.   0.007    0.05     0.4 0.086460.132289\n    245.    570.   0.007    0.05     0.4 0.086460.132289\n");
    Series tds = load({{"id", "tds"}, {"file", "cin.npt"}, {"column", "TDS"}, {"time", {{"kind", "jday"}, {"year", 2001}}}, {"scale", 0.001}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_DOUBLE_EQ(tds.values.front(), 0.569);
    Series cbod2 = load({{"id", "c"}, {"file", "cin.npt"}, {"column", "CBOD2"}, {"time", {{"kind", "jday"}, {"year", 2001}}}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_DOUBLE_EQ(cbod2.values.front(), 0.132289);

    write("stage.json", R"({"times": [0, 1800, 3600], "values": [1, 2, 3]})");
    Series s = load({{"id", "s"}, {"file", "stage.json"}}, 3600, m); ASSERT_TRUE(m.empty()) << m; EXPECT_DOUBLE_EQ(sampleSeries(s, 2700), 2.5);
    write("records.json", R"({"records": [{"time": "2001-09-01 00:00", "value": 5}, {"time": "2001-09-01 01:00", "value": 7}]})");
    Series rec = load({{"id", "rec"}, {"file", "records.json"}}, 3600, m); ASSERT_TRUE(m.empty()) << m; EXPECT_EQ(rec.times, (std::vector<double>{0, 3600}));

    // A repeated time is a jump: the earlier value holds until a millisecond before it.
    write("jump.csv", "t,v\n09/01/2001 00:00:00,1\n09/01/2001 00:30:00,1\n09/01/2001 00:30:00,2\n09/01/2001 01:00:00,2\n");
    Series jmp = load({{"id", "j"}, {"file", "jump.csv"}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_DOUBLE_EQ(sampleSeries(jmp, 1800), 2); EXPECT_NEAR(sampleSeries(jmp, 1799.99), 1, 1e-9);
    write("back.csv", "t,v\n09/01/2001 00:30:00,1\n09/01/2001 00:00:00,2\n");
    load({{"id", "b"}, {"file", "back.csv"}, {"coverage", "clamp"}}, 3600, m); EXPECT_NE(m.find("times must increase"), std::string::npos) << m;
    // A local wall clock seven hours behind UTC lands the same instants an hour earlier than the UTC file.
    Series mst = load({{"id", "q"}, {"file", "flow.csv"}, {"time", {{"kind", "datetime"}, {"utc_offset_h", -7}}}, {"coverage", "clamp"}}, 3600, m); ASSERT_TRUE(m.empty()) << m;
    EXPECT_DOUBLE_EQ(mst.times.front(), 7 * 3600);
}

TEST(SeriesFiles, ReferencesExpandIntoRecordsAndRefuseMixedForms) {
    write("inflow.csv", "datetime,q,t\n09/01/2001 00:00:00,0.001,12\n09/01/2001 00:30:00,0.002,13\n09/01/2001 01:00:00,0.003,14\n");
    write("gate.dat", "09/01/2001 00:00:00 0.2\n09/01/2001 00:45:00 0.3\n");
    OperationsContext context{dir().string(), kEpoch, 3600};
    std::string m;
    J doc{{"timeseries", J::array({{{"id", "q"}, {"file", "inflow.csv"}, {"column", "q"}}, {{"id", "t"}, {"file", "inflow.csv"}, {"column", "t"}},
                                   {{"id", "g"}, {"file", "gate.dat"}, {"interpolation", "step"}, {"coverage", "clamp"}}})},
          {"sources", J::array({{{"id", "in"}, {"column", 0}, {"schedule", {{"@series", {{"discharge_m3_s", "q"}, {"temperature_c", "t"}}}}}}})},
          {"structures", J::array({{{"id", "pump"}, {"type", "pump"}, {"column", 0}, {"capacity_m3_s", -1.0}, {"schedule", {{"@series", {{"scheduled_discharge_m3_s", "g"}}}}}}})},
          {"meteorology", {{"records", {{"@series", {{"air_temperature_c", "t"}, {"wind_speed_m_s", {{"series", "q"}, {"scale_per_column", J::array({1, 0.5})}}}}}}}}}};
    ASSERT_TRUE(expandSeriesReferences(doc, context, m)) << m;
    EXPECT_FALSE(doc.contains("timeseries"));
    const J expected{{"records", J::array({{{"time_s", 0}, {"discharge_m3_s", 0.001}, {"temperature_c", 12}}, {{"time_s", 1800}, {"discharge_m3_s", 0.002}, {"temperature_c", 13}},
                                            {{"time_s", 3600}, {"discharge_m3_s", 0.003}, {"temperature_c", 14}}})}, {"interpolation", "linear"}};
    EXPECT_EQ(doc["sources"][0]["schedule"], expected) << doc["sources"][0]["schedule"].dump();
    const J &gate = doc["structures"][0]["schedule"];
    EXPECT_EQ(gate["interpolation"], "step"); EXPECT_EQ(gate["records"].size(), 2u); EXPECT_EQ(gate["records"][1]["time_s"], 2700); EXPECT_EQ(gate["records"][1]["scheduled_discharge_m3_s"], 0.3);
    const J &records = doc["meteorology"]["records"];
    ASSERT_EQ(records.size(), 3u); EXPECT_EQ(records[1]["air_temperature_c"], 13); EXPECT_EQ(records[1]["wind_speed_m_s"], J::array({0.002, 0.001}));

    J bad = doc; bad["timeseries"] = J::array({{{"id", "q"}, {"file", "inflow.csv"}}});
    bad["sources"][0]["schedule"] = J{{"@series", {{"discharge_m3_s", "nope"}}}};
    EXPECT_FALSE(expandSeriesReferences(bad, context, m)); EXPECT_EQ(m, "sources 'in': unknown series 'nope'");
    bad["sources"][0]["schedule"] = J{{"@series", {{"discharge_m3_s", "q"}}}, {"records", J::array()}};
    EXPECT_FALSE(expandSeriesReferences(bad, context, m)); EXPECT_NE(m.find("cannot mix the two"), std::string::npos) << m;
    bad["timeseries"] = J::array({{{"id", "q"}, {"file", "inflow.csv"}}, {{"id", "g"}, {"file", "gate.dat"}, {"interpolation", "step"}, {"coverage", "clamp"}}});
    bad["sources"][0]["schedule"] = J{{"@series", {{"discharge_m3_s", "g"}}}, {"interpolation", "linear"}};
    EXPECT_FALSE(expandSeriesReferences(bad, context, m)); EXPECT_NE(m.find("a linear schedule cannot use a step series"), std::string::npos) << m;
    bad["timeseries"] = J::array({{{"id", "q"}, {"file", "inflow.csv"}}, {{"id", "q"}, {"file", "inflow.csv"}}});
    EXPECT_FALSE(expandSeriesReferences(bad, context, m)); EXPECT_EQ(m, "timeseries ids must be unique: q");
}

TEST(SeriesFiles, FileBackedScheduleMatchesTheInlineScheduleAndShiftsAreCaught) {
    const std::string csv = write("inflow.csv", "datetime,q,t\n09/01/2001 00:00:00,0.001,12\n09/01/2001 00:30:00,0.002,13\n09/01/2001 01:00:00,0.003,14\n");
    auto basin = [&](FVQualComponent &c) {
        set(c, "geometry_counts", {1, 1}); set(c, "geometry_values", {10., 10., 5., 10., 900., 3600.});
        set(c, "start_datetime", "2001-09-01T00:00:00Z");
    };
    FVQualComponent files("files"); basin(files);
    set(files, "timeseries", wrap("timeseries", J::array({{{"id", "q"}, {"file", csv}, {"column", "q"}}, {{"id", "t"}, {"file", csv}, {"column", "t"}}})));
    set(files, "sources", wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"placement", "uniform"}, {"schedule", {{"@series", {{"discharge_m3_s", "q"}, {"temperature_c", "t"}}}}}}})));
    runToDone(files);
    FVQualComponent inline_("inline"); basin(inline_);
    set(inline_, "sources", wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"placement", "uniform"}, {"schedule", {{"interpolation", "linear"}, {"records", J::array({
        {{"time_s", 0}, {"discharge_m3_s", 0.001}, {"temperature_c", 12}}, {{"time_s", 1800}, {"discharge_m3_s", 0.002}, {"temperature_c", 13}}, {{"time_s", 3600}, {"discharge_m3_s", 0.003}, {"temperature_c", 14}}})}}}}})));
    runToDone(inline_);
    EXPECT_DOUBLE_EQ(ledger(files, "budget_water_source_in"), ledger(inline_, "budget_water_source_in"));
    EXPECT_DOUBLE_EQ(ledger(files, "budget_heat_source_in"), ledger(inline_, "budget_heat_source_in"));
    // The ramp integrates to 0.002 * 3600 = 7.2 m3 exactly; the solver samples it at the start of each
    // 300 s internal step, so the left sum is 7.2 - 0.5 * (0.002 / 3600 * 300) * 3600 = 6.9 m3.
    EXPECT_NEAR(ledger(files, "budget_water_source_in"), 6.9, 0.05);
    // The argument serializes back unexpanded, so the composition round-trips.
    std::string text, m; ASSERT_TRUE(argument(files, "sources")->serialize(AT::JSON, text, m));
    EXPECT_TRUE(J::parse(text)["value"][0]["schedule"].contains("@series"));
    // Mutant: the same file read twelve hours late (a wall clock given the wrong zone) changes the budget.
    FVQualComponent shifted("shifted"); basin(shifted);
    set(shifted, "timeseries", wrap("timeseries", J::array({{{"id", "q"}, {"file", csv}, {"column", "q"}, {"time", {{"kind", "datetime"}, {"utc_offset_h", -12}}}, {"coverage", "clamp"}},
                                                           {{"id", "t"}, {"file", csv}, {"column", "t"}, {"time", {{"kind", "datetime"}, {"utc_offset_h", -12}}}, {"coverage", "clamp"}}})));
    set(shifted, "sources", wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"placement", "uniform"}, {"schedule", {{"@series", {{"discharge_m3_s", "q"}, {"temperature_c", "t"}}}}}}})));
    runToDone(shifted);
    EXPECT_NEAR(ledger(shifted, "budget_water_source_in"), 3.6, 1e-9);
    // Strict coverage refuses the shifted file at initialization with the series named.
    FVQualComponent strict("strict"); basin(strict);
    set(strict, "timeseries", wrap("timeseries", J::array({{{"id", "q"}, {"file", csv}, {"column", "q"}, {"time", {{"kind", "datetime"}, {"utc_offset_h", -12}}}}})));
    set(strict, "sources", wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"schedule", {{"@series", {{"discharge_m3_s", "q"}}}}}}})));
    strict.initialize(); EXPECT_EQ(strict.status(), CS::Failed);
    ASSERT_FALSE(strict.errors().empty()); EXPECT_NE(strict.errors().back().message.find("timeseries 'q': the series covers 43200"), std::string::npos) << strict.errors().back().message;
}

TEST(SeriesFiles, LinearSchedulesIntegrateTheRampAndStepSchedulesHold) {
    for (const bool linear : {true, false}) {
        FVQualComponent c(linear ? "linear" : "step");
        set(c, "geometry_counts", {1, 1}); set(c, "geometry_values", {10., 10., 5., 10., 1., 1.}); set(c, "maximum_time_step_s", {0.05});
        set(c, "sources", wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"temperature_c", 10.}, {"schedule", {{"interpolation", linear ? "linear" : "step"},
            {"records", J::array({{{"time_s", 0}, {"discharge_m3_s", 1.}}, {{"time_s", 1}, {"discharge_m3_s", 2.}}})}}}}})));
        runToDone(c);
        if (linear) EXPECT_NEAR(ledger(c, "budget_water_source_in"), 1.5, 0.05); else EXPECT_NEAR(ledger(c, "budget_water_source_in"), 1.0, 1e-12);
    }
    // Edits are validated once the component is initialized (a fresh component defers to initialize()).
    FVQualComponent bad("bad"); set(bad, "geometry_counts", {1, 1}); set(bad, "geometry_values", {10., 10., 5., 10., 1., 1.});
    bad.initialize(); ASSERT_EQ(bad.status(), CS::Initialized);
    std::string m;
    EXPECT_FALSE(argument(bad, "sources")->initialize(wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"schedule", {{"interpolation", "cubic"}, {"records", J::array({{{"time_s", 0}, {"discharge_m3_s", 1.}}})}}}}})).dump(), AT::JSON, m));
    EXPECT_NE(m.find("schedule interpolation must be linear or step"), std::string::npos) << m;
    EXPECT_FALSE(argument(bad, "sources")->initialize(wrap("sources", J::array({{{"id", "in"}, {"column", 0}, {"schedule", {{"records", J::array({{{"time_s", 0}, {"discharge_m3_s", 1.}}})}, {"extra", 1}}}}})).dump(), AT::JSON, m));
    EXPECT_NE(m.find("unknown schedule field: extra"), std::string::npos) << m;
}

TEST(SeriesFiles, SectionsReadFromFilesEqualInlineSections) {
    const J rows = J::array({{{"id", "in"}, {"column", 0}, {"discharge_m3_s", 0.001}, {"temperature_c", 12.}}});
    const std::string bare = write("sources.json", rows.dump()), wrapped = write("sources-wrapped.json", wrap("sources", rows).dump());
    FVQualComponent c("files"); set(c, "geometry_counts", {1, 1}); set(c, "geometry_values", {10., 10., 5., 10., 900., 3600.});
    std::string text, m;
    for (const auto &path : {bare, wrapped}) {
        ASSERT_TRUE(argument(c, "sources")->initialize(J{{"@uri", path}}.dump(), AT::JSON, m)) << m;
        ASSERT_TRUE(argument(c, "sources")->serialize(AT::JSON, text, m)); EXPECT_EQ(J::parse(text), wrap("sources", rows));
    }
    EXPECT_FALSE(argument(c, "sources")->initialize(J{{"@uri", (dir() / "absent.json").string()}}.dump(), AT::JSON, m)); EXPECT_FALSE(m.empty());
    // Inline payloads keep their rule: the bare value is still refused.
    EXPECT_FALSE(argument(c, "sources")->initialize(rows.dump(), AT::JSON, m)); EXPECT_EQ(m, "expected fvqual.operations/1.0 with matching section and value");
}

TEST(SeriesFiles, CalendarAnchorsSetTheEpochAndTheDuration) {
    auto value = [](FVQualComponent &c, const std::string &id) { std::string text, m; EXPECT_TRUE(argument(c, id)->serialize(AT::JSON, text, m)); return J::parse(text)["values"][0].get<double>(); };
    FVQualComponent c("calendar"); set(c, "geometry_counts", {1, 1}); set(c, "geometry_values", {10., 10., 5., 10., 900., 86400.});
    set(c, "start_datetime", "09/01/2001 00:00:00"); set(c, "end_datetime", J{{"values", J::array({"2001-09-01T01:00:00Z"})}});
    c.initialize(); ASSERT_EQ(c.status(), CS::Initialized) << (c.errors().empty() ? "" : c.errors().back().message);
    EXPECT_DOUBLE_EQ(value(c, "epoch_julian_day"), kEpoch); EXPECT_DOUBLE_EQ(value(c, "duration_s"), 3600);
    for (const auto &[start, end, duration, expected] : std::vector<std::tuple<std::string, std::string, J, std::string>>{
             {"", "2001-09-01T01:00:00Z", J(), "end_datetime needs start_datetime"},
             {"2001-09-01", "2001-08-31", J(), "end_datetime must be after start_datetime"},
             {"2001-09-01", "2001-09-02", J{{"values", {3600.}}}, "give end_datetime or duration_s, not both"},
             {"yesterday", "", J(), "start_datetime 'yesterday' is not calendar text"}}) {
        FVQualComponent bad("bad"); set(bad, "geometry_counts", {1, 1}); set(bad, "geometry_values", {10., 10., 5., 10., 900., 86400.});
        if (!start.empty()) set(bad, "start_datetime", start);
        if (!end.empty()) set(bad, "end_datetime", end);
        if (!duration.is_null()) set(bad, "duration_s", duration);
        bad.initialize(); ASSERT_EQ(bad.status(), CS::Failed) << start << " " << end;
        EXPECT_NE(bad.errors().back().message.find(expected), std::string::npos) << bad.errors().back().message;
    }
}
