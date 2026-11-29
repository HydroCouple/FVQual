// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin
//
// Expands the `timeseries` section: every schedule or weather `records` written as
// {"@series": ...} becomes explicit records at the union of the series' sample times,
// so the validator and the solver see the same JSON an inline composition gives them.
#include "fvqual/forcing/operationsconfiguration.h"
#include "fvqual/forcing/seriesfile.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace FVQual::Forcing {
namespace {
using J = nlohmann::json;
void require(bool condition, const std::string &text) { if (!condition) throw std::invalid_argument(text); }

struct Registry {
    std::map<std::string, Series> series;
    const Series &at(const std::string &id, const std::string &where) const {
        const auto it = series.find(id); require(it != series.end(), where + ": unknown series '" + id + "'"); return it->second;
    }
};

//! Record times: 0, every sample time of the referenced series inside the run, and nothing past it.
std::vector<double> knots(const std::vector<const Series *> &used, double duration) {
    std::set<double> times{0.0};
    for (const auto *s : used) for (double t : s->times) if (t > 0 && (duration <= 0 || t <= duration + 1.0e-9)) times.insert(t);
    return {times.begin(), times.end()};
}

//! A reference: a series id, or (weather only) {"series": id, "scale_per_column": [...]}.
struct Ref { std::string id; std::vector<double> scale; };
Ref reference(const J &v, const std::string &where, bool allowScale) {
    if (v.is_string()) return {v.get<std::string>(), {}};
    require(allowScale && v.is_object() && v.contains("series") && v.at("series").is_string(),
            where + ": a series reference is a series id" + (allowScale ? std::string(" or {\"series\": id, \"scale_per_column\": [...]}") : std::string()));
    Ref r{v.at("series").get<std::string>(), {}};
    for (const auto &[key, x] : v.items()) { (void)x; require(key == "series" || key == "scale_per_column", where + ": unknown series reference field: " + key); }
    if (v.contains("scale_per_column")) {
        require(v.at("scale_per_column").is_array() && !v.at("scale_per_column").empty(), where + ": scale_per_column must be a nonempty array");
        for (const auto &x : v.at("scale_per_column")) { require(x.is_number() && std::isfinite(x.get<double>()), where + ": scale_per_column values must be finite numbers"); r.scale.push_back(x); }
    }
    return r;
}

void expandSchedule(J &row, const Registry &registry, const OperationsContext &context, const std::string &where) {
    J &schedule = row.at("schedule");
    if (!schedule.is_object() || !schedule.contains("@series")) return;
    for (const auto &[key, v] : schedule.items()) {
        (void)v;
        require(key == "@series" || key == "interpolation", where + ": a schedule names series for every control, or lists records; it cannot mix the two (unknown field '" + key + "')");
    }
    const J &refs = schedule.at("@series"); require(refs.is_object() && !refs.empty(), where + ": @series must map controls to series ids");
    std::map<std::string, const Series *> controls, species;
    std::vector<const Series *> used; bool allLinear = true;
    auto take = [&](const J &v) { const Series &s = registry.at(reference(v, where, false).id, where); used.push_back(&s); allLinear = allLinear && s.linear; return &s; };
    for (const auto &[control, v] : refs.items()) {
        if (control == "concentrations") {
            require(v.is_object() && !v.empty(), where + ": @series concentrations must map species to series ids");
            for (const auto &[id, r] : v.items()) species[id] = take(r);
        } else controls[control] = take(v);
    }
    const std::string mode = schedule.value("interpolation", allLinear ? "linear" : "step");
    require(mode == "linear" || mode == "step", where + ": schedule interpolation must be linear or step");
    require(mode == "step" || allLinear, where + ": a linear schedule cannot use a step series; set the schedule's interpolation to step");
    J records = J::array();
    for (double t : knots(used, context.durationSeconds)) {
        J r{{"time_s", t}};
        for (const auto &[control, s] : controls) r[control] = sampleSeries(*s, t);
        if (!species.empty()) { J k = J::object(); for (const auto &[id, s] : species) k[id] = sampleSeries(*s, t); r["concentrations"] = k; }
        records.push_back(r);
    }
    schedule = J{{"records", records}, {"interpolation", mode}};
}

void expandWeather(J &meteorology, const Registry &registry, const OperationsContext &context) {
    if (!meteorology.is_object() || !meteorology.contains("records")) return;
    J &records = meteorology.at("records");
    if (!records.is_object() || !records.contains("@series")) return;
    const std::string where = "meteorology records";
    for (const auto &[key, v] : records.items()) { (void)v; require(key == "@series", where + ": an @series object cannot carry other keys (unknown field '" + key + "')"); }
    const J &refs = records.at("@series"); require(refs.is_object() && !refs.empty(), where + ": @series must map weather fields to series ids");
    std::vector<const Series *> used; std::map<std::string, std::pair<const Series *, std::vector<double>>> fields;
    for (const auto &[field, v] : refs.items()) {
        const Ref r = reference(v, where, true); const Series &s = registry.at(r.id, where); used.push_back(&s); fields[field] = {&s, r.scale};
    }
    J out = J::array();
    for (double t : knots(used, context.durationSeconds)) {
        J r{{"time_s", t}};
        for (const auto &[field, fs] : fields) {
            const double v = sampleSeries(*fs.first, t);
            if (fs.second.empty()) r[field] = v;
            else { J a = J::array(); for (double k : fs.second) a.push_back(v * k); r[field] = a; }
        }
        out.push_back(r);
    }
    records = out;
}
} // namespace

bool expandSeriesReferences(J &configuration, const OperationsContext &context, std::string &message)
{
    try {
        require(configuration.is_object(), "operations configuration must be an object");
        Registry registry;
        if (configuration.contains("timeseries")) {
            const J &rows = configuration.at("timeseries"); require(rows.is_array(), "timeseries must be an array");
            for (const auto &row : rows) {
                SeriesSpec spec;
                if (!readSeriesSpec(row, spec, message)) throw std::invalid_argument(message);
                require(!registry.series.contains(spec.id), "timeseries ids must be unique: " + spec.id);
                Series series;
                if (!loadSeries(spec, context.referenceDirectory, context.epochJulianDay, context.durationSeconds, series, message)) throw std::invalid_argument(message);
                registry.series.emplace(spec.id, std::move(series));
            }
            configuration.erase("timeseries");
        }
        for (const char *section : {"sources", "structures", "outlet_groups", "internal_transfers", "open_boundaries"}) {
            if (!configuration.contains(section) || !configuration.at(section).is_array()) continue;
            for (auto &row : configuration.at(section)) {
                if (!row.is_object() || !row.contains("schedule")) continue;
                expandSchedule(row, registry, context, std::string(section) + " '" + row.value("id", std::string("?")) + "'");
            }
        }
        if (configuration.contains("meteorology")) expandWeather(configuration.at("meteorology"), registry, context);
        message.clear(); return true;
    } catch (const std::exception &e) { message = e.what(); return false; }
}
} // namespace FVQual::Forcing
