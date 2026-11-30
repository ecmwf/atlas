/*
 * (C) Copyright 2013 ECMWF.
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <limits>
#include <string_view>

#include "atlas/runtime/Exception.h"

extern "C" {

[[noreturn]] void atlas_time_throw(const char* message) {
    atlas::throw_Exception(message);
}

double atlas_time_steady_seconds() {
    using clock = std::chrono::steady_clock;
    static const auto origin = clock::now();
    return std::chrono::duration<double>(clock::now() - origin).count();
}

int atlas_time_wall_now(std::int64_t* seconds, std::int64_t* nanoseconds) {
    const auto now = std::chrono::system_clock::now();
    const auto whole_seconds = std::chrono::floor<std::chrono::seconds>(now);
    *nanoseconds = std::chrono::duration_cast<std::chrono::nanoseconds>(now - whole_seconds).count();
    const auto time = std::chrono::system_clock::to_time_t(
        std::chrono::time_point_cast<std::chrono::system_clock::duration>(whole_seconds));
    constexpr int target_digits = std::numeric_limits<std::int64_t>::digits;
    if constexpr (std::numeric_limits<std::time_t>::digits > target_digits) {
        if (time > static_cast<std::time_t>(std::numeric_limits<std::int64_t>::max())) {
            return ERANGE;
        }
        if constexpr (std::numeric_limits<std::time_t>::is_signed) {
            if (time < static_cast<std::time_t>(std::numeric_limits<std::int64_t>::min())) {
                return ERANGE;
            }
        }
    }
    *seconds = static_cast<std::int64_t>(time);
    return 0;
}

int atlas_time_iso8601(std::int64_t seconds, std::int64_t nanoseconds, char* output, std::size_t output_size) {
    constexpr std::string_view layout = "YYYY-MM-DDThh:mm:ss.nnnnnnnnnZ";
    static_assert(layout.size() == 30);
    if (output_size < layout.size()) {
        return ERANGE;
    }
    if (nanoseconds < 0 || nanoseconds >= 1000000000) {
        return EINVAL;
    }
    if (static_cast<long double>(seconds) < static_cast<long double>(std::numeric_limits<time_t>::lowest()) ||
        static_cast<long double>(seconds) > static_cast<long double>(std::numeric_limits<time_t>::max())) {
        return ERANGE;
    }
    const time_t time = static_cast<time_t>(seconds);
    std::tm utc;
    errno = 0;
    if (!gmtime_r(&time, &utc)) {
        return errno ? errno : ERANGE;
    }
    if (utc.tm_year < -1900 || utc.tm_year > 8099) {
        return ERANGE;
    }
    std::memcpy(output, layout.data(), layout.size());
    const auto write_digits = [](char* out, int width, std::int64_t value) {
        for (int i = width - 1; i >= 0; --i) {
            out[i] = static_cast<char>('0' + value % 10);
            value /= 10;
        }
        return value == 0;
    };
    if (!write_digits(output, 4, utc.tm_year + 1900) || !write_digits(output + 5, 2, utc.tm_mon + 1) ||
        !write_digits(output + 8, 2, utc.tm_mday) || !write_digits(output + 11, 2, utc.tm_hour) ||
        !write_digits(output + 14, 2, utc.tm_min) || !write_digits(output + 17, 2, utc.tm_sec) ||
        !write_digits(output + 20, 9, nanoseconds)) {
        return ERANGE;
    }
    return 0;
}

}
