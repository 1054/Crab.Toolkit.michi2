// The random numbers of the core. A search takes them from a Random, so that
// a test can script them.

#pragma once

#include <cmath>
#include <cstdint>
#include <random>

namespace michi2 {

/// Where a search takes its random numbers from.
class Random {
public:
    virtual ~Random() = default;
    /// One of 0, ..., n-1, each as likely as any other (n at least 1).
    virtual long below(long n) = 0;
    /// A number from the normal distribution with this mean and this width.
    virtual float normal(float mean, float sigma) = 0;
};

/// std::mt19937, which every standard library gives the same, turned into the
/// two kinds of draws (the distributions of <random> are not the same).
class SeededRandom : public Random {
public:
    explicit SeededRandom(uint32_t seed = 1u) : engine_(seed) {}

    long below(long n) override {
        const uint32_t range = uint32_t(n);
        for (;;) {
            const uint64_t multiple = uint64_t(engine_()) * range;  // Lemire: almost always one draw
            if (uint32_t(multiple) >= (0u - range) % range) return long(multiple >> 32);
        }
    }

    float normal(float mean, float sigma) override {
        // Box-Muller on two numbers in (0, 1] and [0, 1)
        const double first = (double(engine_() >> 8) + 1.0) * 0x1.0p-24;
        const double second = double(engine_() >> 8) * 0x1.0p-24;
        return mean + sigma * float(std::sqrt(-2.0 * std::log(first)) * std::cos(6.283185307179586 * second));
    }

private:
    std::mt19937 engine_;
};

}  // namespace michi2
