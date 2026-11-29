// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Caleb Buahin

/*!
 * \file   seriesfile.h
 * \brief  Forcing and boundary time series read from files (the `timeseries` section).
 *
 * A composition names each series once, in the `timeseries` operations section, and
 * schedules or weather records refer to it by id. The reader turns the file's own clock
 * (calendar text, W2 Julian days, elapsed seconds or days) into elapsed seconds on the
 * model clock anchored by `epoch_julian_day`, so the solver never sees a calendar.
 */
#ifndef FVQUAL_FORCING_SERIESFILE_H
#define FVQUAL_FORCING_SERIESFILE_H
#include "fvqual/fvqual_export.h"
#include <nlohmann/json.hpp>
#include <string>
#include <vector>

namespace FVQual::Forcing {

//! One row of the `timeseries` section: where a series lives and how to read it.
struct SeriesSpec {
    std::string id, file;
    std::string format;      //!< csv, w2-npt, swmm-dat or json; empty takes the file extension.
    std::string column;      //!< Header name or 1-based data column; empty is the first data column.
    std::string timeKind;    //!< datetime, elapsed_s, elapsed_day or jday; empty is the format's default.
    int jdayYear = 0;        //!< Year of Julian day 1 for `jday` files.
    double utcOffsetHours = 0.0, scale = 1.0, offset = 0.0;
    bool linear = true;      //!< Interpolation between samples: linear, or step (hold).
    bool clamp = false;      //!< Coverage: clamp holds the end values outside the record; strict refuses a gap.
};

//! A loaded series on the model clock: elapsed seconds, strictly increasing.
struct Series {
    std::vector<double> times, values;
    bool linear = true, clamp = false;
};

//! Reads one `timeseries` row. Unknown keys and bad enumerations are refused by name.
FVQual_EXPORT bool readSeriesSpec(const nlohmann::json &row, SeriesSpec &spec, std::string &message);

/*!
 * \brief Loads a series and converts its times to elapsed seconds.
 * \param spec               The row of the `timeseries` section.
 * \param referenceDirectory Base for a relative `file` (the composition's directory).
 * \param epochJulianDay     Model clock zero (UTC).
 * \param durationSeconds    Run length for the coverage check; 0 or less checks only the start.
 * \param series             The loaded series, times in elapsed seconds rounded to the millisecond.
 * \param message            Why the series was refused, naming the series and the file line.
 */
FVQual_EXPORT bool loadSeries(const SeriesSpec &spec, const std::string &referenceDirectory,
                              double epochJulianDay, double durationSeconds, Series &series,
                              std::string &message);

//! Value at \p elapsedSeconds: linear or held between samples, the end values outside them.
FVQual_EXPORT double sampleSeries(const Series &series, double elapsedSeconds);

/*!
 * \brief Seconds from the model clock's zero to a calendar instant, rounded to the millisecond.
 *
 * The instant is given split (the Julian day of its midnight, the seconds into that day) so the
 * difference is formed in seconds and does not inherit the 50 µs that a Julian day near 2.45 million
 * carries in double precision.
 * \param epochJulianDay Model clock zero (UTC).
 * \param midnightJulianDay Julian day of the instant's UTC midnight (ends in .5).
 * \param secondsOfDay Seconds after that midnight.
 * \return Elapsed seconds, negative before the epoch.
 */
FVQual_EXPORT double elapsedSeconds(double epochJulianDay, double midnightJulianDay, double secondsOfDay);

//! As parseDateTime(), split into the Julian day of the UTC midnight and the seconds into the day.
FVQual_EXPORT bool parseDateTimeSplit(const std::string &text, double &midnightJulianDay, double &secondsOfDay);

/*!
 * \brief Calendar text to a UTC Julian day.
 *
 * Accepts `MM/DD/YYYY[ HH:MM[:SS[.f]]]` and `YYYY-MM-DD[[ T]HH:MM[:SS[.f]]][Z|+HH:MM|-HH:MM]`.
 * Without a zone the text is read as UTC.
 */
FVQual_EXPORT bool parseDateTime(const std::string &text, double &julianDay);

} // namespace FVQual::Forcing
#endif
