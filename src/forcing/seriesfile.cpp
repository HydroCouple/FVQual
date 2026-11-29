// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin
#include "fvqual/forcing/seriesfile.h"
#include "fvqual/io/w2timeseries.h"
#include "hydrocouplesdk/io/uriresolver.h"
#include "hydrocouplesdk/temporal/timedata.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace FVQual::Forcing {
namespace {
using J = nlohmann::json;
void require(bool condition, const std::string &text) { if (!condition) throw std::invalid_argument(text); }

std::string lower(std::string s) { for (auto &c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c))); return s; }
std::string trim(const std::string &s) {
    const auto a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
bool number(const std::string &token, double &value) {
    if (token.empty()) return false;
    char *end = nullptr; value = std::strtod(token.c_str(), &end);
    return end != token.c_str() && *end == '\0' && std::isfinite(value);
}
std::vector<std::string> splitCsv(const std::string &line) {
    std::vector<std::string> fields; std::string field; bool quoted = false;
    for (char c : line) {
        if (c == '"') quoted = !quoted;
        else if (c == ',' && !quoted) { fields.push_back(trim(field)); field.clear(); }
        else field += c;
    }
    fields.push_back(trim(field)); return fields;
}
std::vector<std::string> splitWhite(const std::string &line) {
    std::istringstream in(line); std::vector<std::string> t; std::string s; while (in >> s) t.push_back(s); return t;
}
std::string lines(const std::string &text, std::vector<std::string> &out) {
    std::istringstream in(text); std::string line; while (std::getline(in, line)) { if (!line.empty() && line.back() == '\r') line.pop_back(); out.push_back(line); } return {};
}
bool comment(const std::string &line) { const auto t = trim(line); return t.empty() || t[0] == '#' || t[0] == ';'; }

//! Chooses the data column: a header name first (case-insensitive), then a string of digits as a 1-based index.
int chooseColumn(const std::string &column, const std::vector<std::string> &names, const std::string &where) {
    if (column.empty()) return 0;
    for (size_t i = 0; i < names.size(); ++i) if (lower(names[i]) == lower(column)) return static_cast<int>(i);
    double index;
    if (number(column, index)) { require(index >= 1 && index <= names.size() && index == std::floor(index), where + ": column " + column + " is outside 1 to " + std::to_string(names.size())); return static_cast<int>(index) - 1; }
    std::string list; for (const auto &n : names) list += (list.empty() ? "" : ", ") + n;
    throw std::invalid_argument(where + ": column '" + column + "' not found (columns: " + list + ")");
}

struct Raw { std::vector<double> times, values, seconds; std::string timeKind; }; // datetime rows: times = midnight JD, seconds = into the day

Raw readCsv(const std::string &text, const SeriesSpec &spec, const std::string &where) {
    std::vector<std::string> all; lines(text, all);
    Raw raw; raw.timeKind = spec.timeKind.empty() ? "datetime" : spec.timeKind;
    std::vector<std::string> names; int col = -1; size_t n = 0;
    for (const auto &line : all) {
        ++n; if (comment(line)) continue;
        auto fields = splitCsv(line);
        require(fields.size() >= 2, where + ":" + std::to_string(n) + ": a row needs a time and at least one value");
        if (col < 0) {
            double probe;
            if (!number(fields[1], probe)) { names.assign(fields.begin() + 1, fields.end()); col = chooseColumn(spec.column, names, where); continue; }
            for (size_t i = 1; i < fields.size(); ++i) names.push_back("COL" + std::to_string(i));
            col = chooseColumn(spec.column, names, where);
        }
        require(fields.size() > static_cast<size_t>(col) + 1, where + ":" + std::to_string(n) + ": row has " + std::to_string(fields.size() - 1) + " values but the series is column " + std::to_string(col + 1));
        double t, v;
        double sod = 0;
        if (raw.timeKind == "datetime") require(parseDateTimeSplit(fields[0], t, sod), where + ":" + std::to_string(n) + ": cannot read '" + fields[0] + "' as a time (set time.kind for elapsed or Julian-day files)");
        else require(number(fields[0], t), where + ":" + std::to_string(n) + ": cannot read '" + fields[0] + "' as a number");
        require(number(fields[col + 1], v), where + ":" + std::to_string(n) + ": cannot read '" + fields[col + 1] + "' as a number");
        raw.times.push_back(t); raw.seconds.push_back(sod); raw.values.push_back(v);
    }
    return raw;
}

Raw readDat(const std::string &text, const SeriesSpec &spec, const std::string &where) {
    std::vector<std::string> all; lines(text, all);
    Raw raw; raw.timeKind = spec.timeKind.empty() ? "datetime" : spec.timeKind;
    size_t n = 0;
    for (const auto &line : all) {
        ++n; if (comment(line)) continue;
        auto t = splitWhite(line);
        double time, v, sod = 0;
        if (raw.timeKind == "datetime") {
            require(t.size() == 3 || t.size() == 2, where + ":" + std::to_string(n) + ": expected 'date time value' (or 'date value')");
            const std::string stamp = t.size() == 3 ? t[0] + " " + t[1] : t[0];
            require(parseDateTimeSplit(stamp, time, sod), where + ":" + std::to_string(n) + ": cannot read '" + stamp + "' as a time");
            require(number(t.back(), v), where + ":" + std::to_string(n) + ": cannot read '" + t.back() + "' as a number");
        } else {
            require(t.size() == 2, where + ":" + std::to_string(n) + ": expected 'time value'");
            require(number(t[0], time), where + ":" + std::to_string(n) + ": cannot read '" + t[0] + "' as a number");
            require(number(t[1], v), where + ":" + std::to_string(n) + ": cannot read '" + t[1] + "' as a number");
        }
        raw.times.push_back(time); raw.seconds.push_back(sod); raw.values.push_back(v);
    }
    return raw;
}

//! W2 writes data in 8-character fields, and two fields can run together ("0.086460.132289").
//! A data line with such a token is re-split on the 8-character grid.
std::string respaceW2Fields(const std::string &text) {
    std::vector<std::string> all; lines(text, all);
    std::string out;
    for (const auto &line : all) {
        bool touching = false;
        for (const auto &token : splitWhite(line)) if (std::count(token.begin(), token.end(), '.') > 1) touching = true;
        if (touching) {
            std::string respaced;
            for (size_t i = 0; i < line.size(); i += 8) respaced += line.substr(i, 8) + " ";
            out += respaced + "\n";
        } else out += line + "\n";
    }
    return out;
}

Raw readNpt(const std::string &rawText, const SeriesSpec &spec, const std::string &where) {
    const std::string text = respaceW2Fields(rawText);
    IO::W2TimeSeries ts; std::string message; std::istringstream in(text);
    require(ts.parse(in, where, message), where + ": " + message);
    const int col = chooseColumn(spec.column, ts.columnNames(), where);
    Raw raw; raw.timeKind = spec.timeKind.empty() ? "jday" : spec.timeKind;
    for (double day : ts.time()) { raw.times.push_back(day); raw.seconds.push_back(0); raw.values.push_back(ts.valueAt(day, col)); }
    return raw;
}

Raw readJson(const std::string &text, const SeriesSpec &spec, const std::string &where) {
    const auto j = J::parse(text);
    Raw raw; raw.timeKind = spec.timeKind.empty() ? "elapsed_s" : spec.timeKind;
    if (j.is_object() && j.contains("records")) {
        require(j.at("records").is_array(), where + ": records must be an array");
        for (const auto &r : j.at("records")) {
            require(r.is_object() && r.contains("time") && r.contains("value"), where + ": each record needs time and value");
            double t, sod = 0;
            if (r.at("time").is_string()) { require(parseDateTimeSplit(r.at("time"), t, sod), where + ": cannot read '" + r.at("time").get<std::string>() + "' as a time"); raw.timeKind = "datetime"; }
            else { require(r.at("time").is_number(), where + ": time must be a number or calendar text"); t = r.at("time"); }
            require(r.at("value").is_number(), where + ": value must be a number");
            raw.times.push_back(t); raw.seconds.push_back(sod); raw.values.push_back(r.at("value"));
        }
        return raw;
    }
    require(j.is_object() && j.contains("times") && j.contains("values") && j.at("times").is_array() && j.at("values").is_array(), where + ": expected {\"times\": [...], \"values\": [...]} or {\"records\": [...]}");
    require(j.at("times").size() == j.at("values").size(), where + ": times and values must have the same length");
    for (size_t i = 0; i < j.at("times").size(); ++i) {
        require(j.at("times")[i].is_number() && j.at("values")[i].is_number(), where + ": times and values must be numbers");
        raw.times.push_back(j.at("times")[i]); raw.seconds.push_back(0); raw.values.push_back(j.at("values")[i]);
    }
    return raw;
}

std::string formatOf(const SeriesSpec &spec) {
    if (!spec.format.empty()) return spec.format;
    const std::string ext = lower(std::filesystem::path(spec.file.substr(0, spec.file.find_first_of("?#"))).extension().string());
    if (ext == ".csv") return "csv"; if (ext == ".npt") return "w2-npt"; if (ext == ".dat") return "swmm-dat"; if (ext == ".json") return "json";
    throw std::invalid_argument("cannot infer the format of '" + spec.file + "' from its extension; set format to csv, w2-npt, swmm-dat or json");
}
} // namespace

bool parseDateTimeSplit(const std::string &text, double &midnightJulianDay, double &secondsOfDay)
{
    static const std::regex us(R"(^\s*(\d{1,2})/(\d{1,2})/(\d{4})(?:[ T](\d{1,2}):(\d{2})(?::(\d{2}(?:\.\d*)?))?)?\s*$)");
    static const std::regex iso(R"(^\s*(\d{4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{2})(?::(\d{2}(?:\.\d*)?))?)?\s*(Z|[+-]\d{2}:?\d{2})?\s*$)");
    std::smatch m; int year, month, day, hour = 0, minute = 0; double second = 0, offsetHours = 0;
    if (std::regex_match(text, m, us)) {
        month = std::stoi(m[1]); day = std::stoi(m[2]); year = std::stoi(m[3]);
        if (m[4].matched) { hour = std::stoi(m[4]); minute = std::stoi(m[5]); if (m[6].matched) second = std::stod(m[6]); }
    } else if (std::regex_match(text, m, iso)) {
        year = std::stoi(m[1]); month = std::stoi(m[2]); day = std::stoi(m[3]);
        if (m[4].matched) { hour = std::stoi(m[4]); minute = std::stoi(m[5]); if (m[6].matched) second = std::stod(m[6]); }
        if (m[7].matched && m[7] != "Z") {
            std::string z = m[7]; const int sign = z[0] == '-' ? -1 : 1; z.erase(std::remove(z.begin(), z.end(), ':'), z.end());
            offsetHours = sign * (std::stoi(z.substr(1, 2)) + std::stoi(z.substr(3, 2)) / 60.0);
        }
    } else return false;
    if (month < 1 || month > 12 || day < 1 || day > 31 || hour > 24 || minute > 59 || second < 0 || second > 60) return false;
    midnightJulianDay = HydroCouple::SDK::Temporal::TimeData::gregorianToJulianDay(year, month, day);
    secondsOfDay = hour * 3600.0 + minute * 60.0 + second - offsetHours * 3600.0;
    return true;
}

bool parseDateTime(const std::string &text, double &julianDay)
{
    double midnight, seconds;
    if (!parseDateTimeSplit(text, midnight, seconds)) return false;
    julianDay = midnight + seconds / 86400.0;
    return true;
}

double elapsedSeconds(double epochJulianDay, double midnightJulianDay, double secondsOfDay)
{
    const double epochMidnight = std::floor(epochJulianDay + 0.5) - 0.5;
    const double epochSeconds = (epochJulianDay - epochMidnight) * 86400.0;
    const double t = (midnightJulianDay - epochMidnight) * 86400.0 + secondsOfDay - epochSeconds;
    return std::round(t * 1.0e3) / 1.0e3;
}

bool readSeriesSpec(const J &row, SeriesSpec &spec, std::string &message)
{
    try {
        require(row.is_object(), "a timeseries row must be an object");
        for (const auto &[key, value] : row.items()) {
            (void)value;
            static const char *known[] = {"id", "file", "format", "column", "time", "scale", "offset", "interpolation", "coverage"};
            require(std::any_of(std::begin(known), std::end(known), [&](const char *k) { return key == k; }), "unknown timeseries field: " + key);
        }
        require(row.contains("id") && row.at("id").is_string() && !row.at("id").get<std::string>().empty(), "a timeseries row needs a nonempty id");
        spec = SeriesSpec{}; spec.id = row.at("id");
        const std::string where = "timeseries '" + spec.id + "'";
        require(row.contains("file") && row.at("file").is_string() && !row.at("file").get<std::string>().empty(), where + ": file is required");
        spec.file = row.at("file");
        if (row.contains("format")) { spec.format = row.at("format"); require(spec.format == "csv" || spec.format == "w2-npt" || spec.format == "swmm-dat" || spec.format == "json", where + ": format must be csv, w2-npt, swmm-dat or json"); }
        if (row.contains("column")) { const auto &c = row.at("column"); require(c.is_string() || c.is_number_integer(), where + ": column must be a header name or a 1-based index"); spec.column = c.is_string() ? c.get<std::string>() : std::to_string(c.get<long long>()); }
        if (row.contains("time")) {
            const auto &t = row.at("time"); require(t.is_object(), where + ": time must be an object");
            for (const auto &[key, value] : t.items()) { (void)value; require(key == "kind" || key == "year" || key == "utc_offset_h", where + ": unknown time field: " + key); }
            if (t.contains("kind")) { spec.timeKind = t.at("kind"); require(spec.timeKind == "datetime" || spec.timeKind == "elapsed_s" || spec.timeKind == "elapsed_day" || spec.timeKind == "jday", where + ": time.kind must be datetime, elapsed_s, elapsed_day or jday"); }
            if (t.contains("year")) { require(t.at("year").is_number_integer(), where + ": time.year must be an integer"); spec.jdayYear = t.at("year"); }
            if (t.contains("utc_offset_h")) { require(t.at("utc_offset_h").is_number(), where + ": time.utc_offset_h must be a number"); spec.utcOffsetHours = t.at("utc_offset_h"); }
        }
        if (row.contains("scale")) { require(row.at("scale").is_number() && std::isfinite(row.at("scale").get<double>()) && row.at("scale").get<double>() != 0, where + ": scale must be a finite nonzero number"); spec.scale = row.at("scale"); }
        if (row.contains("offset")) { require(row.at("offset").is_number() && std::isfinite(row.at("offset").get<double>()), where + ": offset must be a finite number"); spec.offset = row.at("offset"); }
        if (row.contains("interpolation")) { const std::string i = row.at("interpolation"); require(i == "linear" || i == "step", where + ": interpolation must be linear or step"); spec.linear = i == "linear"; }
        if (row.contains("coverage")) { const std::string c = row.at("coverage"); require(c == "strict" || c == "clamp", where + ": coverage must be strict or clamp"); spec.clamp = c == "clamp"; }
        message.clear(); return true;
    } catch (const std::exception &e) { message = e.what(); return false; }
}

bool loadSeries(const SeriesSpec &spec, const std::string &referenceDirectory, double epochJulianDay,
                double durationSeconds, Series &series, std::string &message)
{
    try {
        const std::string where = "timeseries '" + spec.id + "'";
        std::string path = spec.file;
        if (HydroCouple::SDK::IO::uriScheme(path).empty() && std::filesystem::path(path).is_relative() && !referenceDirectory.empty())
            path = (std::filesystem::path(referenceDirectory) / path).string();
        std::string text, io;
        require(HydroCouple::SDK::IO::readReference(path, text, io), where + ": cannot open '" + spec.file + "'" + (io.empty() ? "" : " (" + io + ")"));
        const std::string format = formatOf(spec);
        const std::string origin = where + " (" + spec.file + ")";
        Raw raw = format == "csv" ? readCsv(text, spec, origin) : format == "swmm-dat" ? readDat(text, spec, origin)
                : format == "w2-npt" ? readNpt(text, spec, origin) : readJson(text, spec, origin);
        require(!raw.times.empty(), origin + ": no data rows");
        if (raw.timeKind == "jday") require(spec.jdayYear > 0, where + ": time.year is required for Julian-day files");
        const double yearStart = raw.timeKind == "jday" ? HydroCouple::SDK::Temporal::TimeData::gregorianToJulianDay(spec.jdayYear, 1, 1) : 0.0;
        series = Series{}; series.linear = spec.linear; series.clamp = spec.clamp;
        for (size_t i = 0; i < raw.times.size(); ++i) {
            double t = raw.times[i];
            if (raw.timeKind == "datetime") t = elapsedSeconds(epochJulianDay, t, raw.seconds[i] - spec.utcOffsetHours * 3600.0);
            else if (raw.timeKind == "jday") {
                // Day 1.0 is 1 January 00:00 of time.year; split the day into whole days and seconds.
                const double whole = std::floor(t);
                t = elapsedSeconds(epochJulianDay, yearStart + whole - 1.0, (t - whole) * 86400.0 - spec.utcOffsetHours * 3600.0);
            }
            else if (raw.timeKind == "elapsed_day") t = std::round(t * 86400.0 * 1.0e3) / 1.0e3;
            else t = std::round(t * 1.0e3) / 1.0e3;
            const double v = raw.values[i] * spec.scale + spec.offset;
            require(std::isfinite(t) && std::isfinite(v), origin + ": sample " + std::to_string(i + 1) + " is not finite");
            if (!series.times.empty()) {
                require(t >= series.times.back(), origin + ": times must increase (sample " + std::to_string(i + 1) + ")");
                // A repeated time is a jump: the earlier value holds until a millisecond before it.
                if (t == series.times.back()) series.times.back() -= 1.0e-3;
            }
            series.times.push_back(t); series.values.push_back(v);
        }
        if (!spec.clamp) {
            const bool startOk = series.times.front() <= 1.0e-3;
            const bool endOk = durationSeconds <= 0 || series.times.back() >= durationSeconds - 1.0e-3;
            require(startOk && endOk, where + ": the series covers " + std::to_string(series.times.front()) + " to " + std::to_string(series.times.back()) +
                " s on the model clock but the run needs 0 to " + (durationSeconds > 0 ? std::to_string(durationSeconds) : std::string("the end")) + " s; set coverage: clamp to hold the end values");
        }
        message.clear(); return true;
    } catch (const std::exception &e) { message = e.what(); return false; }
}

double sampleSeries(const Series &s, double t)
{
    if (s.times.empty()) return std::nan("");
    if (t <= s.times.front()) return s.values.front();
    if (t >= s.times.back()) return s.values.back();
    const auto next = std::upper_bound(s.times.begin(), s.times.end(), t);
    const size_t i = static_cast<size_t>(next - s.times.begin());
    if (!s.linear) return s.values[i - 1];
    const double t0 = s.times[i - 1], t1 = s.times[i];
    return t1 > t0 ? s.values[i - 1] + (s.values[i] - s.values[i - 1]) * (t - t0) / (t1 - t0) : s.values[i];
}
} // namespace FVQual::Forcing
