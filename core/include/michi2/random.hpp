// The random numbers of the core. A search takes them from a Random, so that
// a test can script them.

#pragma once

#include <cmath>
#include <cstdint>
#include <random>
#include <stdexcept>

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

/// A stream of random numbers of its own: `std::mt19937_64`, which every
/// standard library gives the same, with the distributions made here (those
/// of <random> are not the same everywhere).
///
/// It is stream `stream` of the base seed `seed`: the two together are made
/// into the state of the engine with std::seed_seq, as the standard lays it
/// down. So a chain or a thread has a stream of its own, whatever the others
/// draw, and the number of chains or threads changes none of them: the result
/// of a run depends on its seed and not on how many threads made it.
class Rng {
public:
    explicit Rng(uint64_t seed = 1u, uint64_t stream = 0u);

    /// A raw draw: 64 bits, each as likely as any other.
    uint64_t next() { return engine_(); }
    /// In [0, 1): every one of the 2^53 numbers of a double there as likely as any other.
    double unit() { return double(engine_() >> 11) * 0x1.0p-53; }
    /// In (0, 1): 0 is left out, for where it would not do (a logarithm).
    double open() { return (double(engine_() >> 11) + 0.5) * 0x1.0p-53; }
    /// One of 0, ..., n-1, exactly as likely as any other (n at least 1).
    long below(long n);
    /// True with probability `p` (0 or 1 included).
    bool chance(double p) { return p <= 0.0 ? false : p >= 1.0 ? true : unit() < p; }
    /// The standard normal distribution.
    double normal();
    /// The exponential distribution of mean 1.
    double exponential() { return -std::log(open()); }

private:
    std::mt19937_64 engine_;
};

inline Rng::Rng(uint64_t seed, uint64_t stream) {
    std::seed_seq words{uint32_t(seed >> 32), uint32_t(seed & 0xffffffffu), uint32_t(stream >> 32), uint32_t(stream & 0xffffffffu)};
    engine_.seed(words);
}

inline long Rng::below(long n) {
    if (n < 1) throw std::invalid_argument("Rng::below: n must be at least 1");
    if (n == 1) return 0;
    const uint64_t range = uint64_t(n);
    // 2^64 is not a multiple of n: the draws from 0 up to what is left over are thrown away, so that all are as likely
    const uint64_t leftover = (uint64_t(0) - range) % range;
    uint64_t draw;
    do {
        draw = engine_();
    } while (draw < leftover);
    return long(draw % range);
}

inline double Rng::normal() {
    // Box-Muller: the first number in (0, 1), so that the logarithm is finite
    const double first = open(), second = unit();
    return std::sqrt(-2.0 * std::log(first)) * std::cos(6.283185307179586476925286766559 * second);
}

}  // namespace michi2
