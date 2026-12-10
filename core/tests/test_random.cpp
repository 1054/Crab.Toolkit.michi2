// The streams of random numbers of the solvers: the engine as the standard
// library gives it, from a seed and a stream number; the distributions made
// here; a stream of its own for every chain and thread.

#include "check.hpp"

#include "michi2/random.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>

using namespace michi2;

namespace {

void test_the_engine() {
    // what the standard library makes of the same seed: mt19937_64 seeded through seed_seq
    Rng ours(42u, 0u);
    std::seed_seq words{0u, 42u, 0u, 0u};
    std::mt19937_64 theirs;
    theirs.seed(words);
    for (int i = 0; i < 10000; ++i) CHECK(ours.next() == theirs());
    // the first draws, written down: the same on every platform, or a
    // standard library does not do what the standard says
    Rng again(42u, 0u);
    const uint64_t first[] = {16114912759750825718ull, 9205235939544245872ull, 70166443961895813ull, 2631639263567194785ull};
    for (uint64_t expected : first) CHECK(again.next() == expected);
    Rng other(42u, 7u);
    const uint64_t seventh[] = {14192223508588325321ull, 8949361241160836185ull};
    for (uint64_t expected : seventh) CHECK(other.next() == expected);
    // a stream is not another, and a seed is not another; the same stream of
    // the same seed is the same
    Rng a(42u, 0u), b(42u, 1u), c(43u, 0u);
    int same = 0;
    for (int i = 0; i < 1000; ++i) same += a.next() == b.next() ? 1 : 0;
    CHECK(same < 10);
    same = 0;
    for (int i = 0; i < 1000; ++i) same += a.next() == c.next() ? 1 : 0;
    CHECK(same < 10);
    Rng d(42u, 1u), e(42u, 1u);
    for (int i = 0; i < 1000; ++i) CHECK(d.next() == e.next());
    // the engine is the Mersenne Twister of 64 bits: the standard says what
    // mt19937_64 makes of its default seed
    std::mt19937_64 plain(5489u);
    for (int i = 0; i < 9999; ++i) plain();
    CHECK(plain() == 9981545732273789042ull);
}

void test_unit_and_open() {
    Rng rng(2026u, 3u);
    const long count = 200000;
    double sum = 0.0, squares = 0.0;
    double smallest = 1.0, largest = 0.0;
    for (long i = 0; i < count; ++i) {
        const double u = rng.unit();
        CHECK(0.0 <= u && u < 1.0);
        const double o = rng.open();
        CHECK(0.0 < o && o < 1.0);
        sum += u;
        squares += u * u;
        smallest = std::min(smallest, o);
        largest = std::max(largest, o);
    }
    const double mean = sum / count;
    CHECK(std::fabs(mean - 0.5) < 0.003);
    CHECK(std::fabs(squares / count - 1.0 / 3.0) < 0.003);
    CHECK(smallest > 0.0 && smallest < 1e-4);
    CHECK(largest < 1.0 && largest > 1.0 - 1e-4);
    // 53 bits: the last of them is used. A number in [0, 1) times 2^53 is a
    // whole number, and an odd one half of the time (with fewer bits the last
    // ones would be 0).
    Rng bits(11u, 5u);
    long odd = 0;
    for (int i = 0; i < 2000; ++i) {
        const double u = bits.unit();
        const uint64_t scaled = uint64_t(u * 9007199254740992.0);
        CHECK(double(scaled) / 9007199254740992.0 == u);
        odd += long(scaled % 2);
    }
    CHECK(std::fabs(double(odd) - 1000.0) < 100.0);
    // a chance
    long hits = 0;
    for (long i = 0; i < 100000; ++i) hits += rng.chance(0.25) ? 1 : 0;
    CHECK(std::fabs(double(hits) / 100000.0 - 0.25) < 0.01);
    CHECK(!rng.chance(0.0));
    CHECK(rng.chance(1.0));
    CHECK(!rng.chance(-1.0));
    CHECK(rng.chance(2.0));
}

void test_below() {
    Rng rng(7u, 9u);
    const long n = 7, draws = 140000;
    std::vector<long> count(size_t(n), 0);
    for (long i = 0; i < draws; ++i) {
        const long value = rng.below(n);
        CHECK(0 <= value && value < n);
        ++count[size_t(value)];
        const long two = rng.below(2);
        CHECK(two == 0 || two == 1);
        CHECK(rng.below(1) == 0);
    }
    // every value about draws / n times, within six standard deviations
    for (long c : count) CHECK(std::fabs(double(c) - double(draws) / double(n)) < 6.0 * std::sqrt(double(draws) / double(n)));
    // a range that is not a power of two and leaves much over below 2^64
    const long big = 1000000007L;
    long even = 0;
    Rng slow(1u, 2u);
    for (int i = 0; i < 1000; ++i) {
        const long value = slow.below(big);
        CHECK(0 <= value && value < big);
        even += value % 2 == 0 ? 1 : 0;
    }
    CHECK(std::fabs(double(even) - 500.0) < 60.0);
    bool threw = false;
    try {
        rng.below(0);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

void test_normal_and_exponential() {
    Rng rng(99u, 4u);
    const long count = 400000;
    double sum = 0.0, squares = 0.0, cubes = 0.0, fourths = 0.0;
    double exp_sum = 0.0, exp_squares = 0.0;
    for (long i = 0; i < count; ++i) {
        const double z = rng.normal();
        CHECK(std::isfinite(z));
        sum += z;
        squares += z * z;
        cubes += z * z * z;
        fourths += z * z * z * z;
        const double e = rng.exponential();
        CHECK(e > 0.0);
        exp_sum += e;
        exp_squares += e * e;
    }
    const double mean = sum / count;
    const double variance = squares / count - mean * mean;
    // a few standard errors of each
    CHECK(std::fabs(mean) < 5.0 / std::sqrt(double(count)));
    CHECK(std::fabs(variance - 1.0) < 5.0 * std::sqrt(2.0 / double(count)));
    CHECK(std::fabs(cubes / count) < 5.0 * std::sqrt(15.0 / double(count)));          // skewness 0
    CHECK(std::fabs(fourths / count - 3.0) < 5.0 * std::sqrt(96.0 / double(count)));  // kurtosis 3
    CHECK(std::fabs(exp_sum / count - 1.0) < 5.0 / std::sqrt(double(count)));
    CHECK(std::fabs(exp_squares / count - 2.0) < 5.0 * std::sqrt(20.0 / double(count)));
}

}  // namespace

void run_tests() {
    test_the_engine();
    test_unit_and_open();
    test_below();
    test_normal_and_exponential();
    std::printf("test_random: all checks done\n");
}

TEST_MAIN()
