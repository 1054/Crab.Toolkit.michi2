// A minimal check framework for the tests of the core: a test program defines
// run_tests() and ends with TEST_MAIN(); it exits with 1 when a check failed.

#pragma once

#include <cmath>
#include <cstdio>
#include <string>

namespace check {

inline int& failures() {
    static int count = 0;
    return count;
}

inline void fail(const char* file, int line, const std::string& what) {
    std::fprintf(stderr, "%s:%d: FAILED: %s\n", file, line, what.c_str());
    ++failures();
}

}  // namespace check

#define CHECK(condition) \
    do { \
        if (!(condition)) check::fail(__FILE__, __LINE__, #condition); \
    } while (false)

#define CHECK_CLOSE(actual, expected, tolerance) \
    do { \
        const double check_actual = (actual), check_expected = (expected); \
        if (!(std::isfinite(check_actual) && std::isfinite(check_expected) && \
              std::fabs(check_actual - check_expected) <= double(tolerance))) { \
            char message[256]; \
            std::snprintf(message, sizeof message, "%s = %.17g, expected %s = %.17g (tolerance %g)", \
                          #actual, check_actual, #expected, check_expected, double(tolerance)); \
            check::fail(__FILE__, __LINE__, message); \
        } \
    } while (false)

#define CHECK_THROWS(statement) \
    do { \
        bool check_threw = false; \
        try { \
            statement; \
        } catch (const michi2::Error&) { \
            check_threw = true; \
        } \
        if (!check_threw) check::fail(__FILE__, __LINE__, #statement " did not throw michi2::Error"); \
    } while (false)

#define TEST_MAIN() \
    int main() { \
        run_tests(); \
        if (check::failures() == 0) return 0; \
        std::fprintf(stderr, "%d check(s) failed.\n", check::failures()); \
        return 1; \
    }
