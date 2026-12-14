// What the solvers say of how far they are: nothing unless asked for; then a line at most every so many seconds, with how much is
// done, and the best solution met -- kept as the best over threads --; and the line of nested sampling.

#include "michi2/progress.hpp"

#include "check.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {

/// What a reporter wrote to a file of its own.
std::string written(FILE* file) {
    std::fflush(file);
    std::string text;
    char block[4096];
    std::rewind(file);
    while (size_t got = std::fread(block, 1, sizeof block, file)) text.append(block, got);
    std::rewind(file);
    return text;
}

std::vector<std::string> lines(const std::string& text) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t k = 0; k < text.size(); ++k) {
        if (text[k] == '\n') {
            out.push_back(text.substr(start, k - start));
            start = k + 1;
        }
    }
    return out;
}

void test_nothing_unless_asked() {
    FILE* file = std::tmpfile();
    CHECK(file != nullptr);
    michi2::Progress quiet("enumerate", 0.0, file);
    CHECK(!quiet.on());
    quiet.step(100.0, 10.0);
    quiet.offer(1.0, {1, 2});
    quiet.nested(3, -4.0, -1.0, 12);
    CHECK(written(file).empty());
    michi2::Progress negative("enumerate", -1.0, file);
    CHECK(!negative.on());
    std::fclose(file);
}

void test_a_line_at_most_every_so_many_seconds() {
    FILE* file = std::tmpfile();
    CHECK(file != nullptr);
    // every 100 seconds: the first step is said at once, what comes in the same breath is not
    michi2::Progress slow("enumerate", 100.0, file);
    slow.offer(586.61, {8, 0, 22, 22, 2});
    slow.step(427680.0, 248000.0);
    slow.step(427680.0, 100.0);
    slow.offer(700.0, {1, 1, 1, 1, 1});  // not the best: not kept
    const std::vector<std::string> said = lines(written(file));
    CHECK(said.size() == 1);
    CHECK(said[0].back() != '\n');  // a line, whole
    // "michi2-core progress enumerate 0.00x 248000 427680 best_chi2=586.61 best=8,0,22,22,2"
    const size_t at = said[0].find(" 248000 427680 best_chi2=586.61 best=8,0,22,22,2");
    CHECK(said[0].compare(0, strlen("michi2-core progress enumerate "), "michi2-core progress enumerate ") == 0 && at != std::string::npos);
    std::fclose(file);
}

void test_the_best_over_threads() {
    FILE* file = std::tmpfile();
    CHECK(file != nullptr);
    michi2::Progress busy("mcmc", 1e-12, file);  // every step said
    constexpr int threads = 8, offers = 2000;
    std::vector<double> lowest(threads, INFINITY);
    std::vector<std::vector<long>> at(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t] {
            std::mt19937 random(1000u + unsigned(t));
            std::uniform_real_distribution<double> uniform(0.0, 1000.0);
            for (int k = 0; k < offers; ++k) {
                const double chi2 = double(int(uniform(random) * 1000.0) / 1000.0) + 0.5;  // values that repeat, over the threads
                const std::vector<long> indices = {long(t), k, 3 - t};
                busy.step(16000.0, 1.0);
                busy.offer(chi2, indices);
                if (chi2 < lowest[t]) {
                    lowest[t] = chi2;
                    at[t] = indices;
                }
            }
        });
    }
    for (std::thread& thread : pool) thread.join();
    double best = INFINITY;
    int where = 0;
    for (int t = 0; t < threads; ++t) {
        if (lowest[t] < best) {
            best = lowest[t];
            where = t;
        }
    }
    const std::vector<std::string> said = lines(written(file));
    CHECK(said.size() >= threads * offers / 2);  // (steps are said when they are due; with every step due, nearly all are)
    char best_text[64];  // as the line prints it: %.10g
    std::snprintf(best_text, sizeof best_text, "%.10g", best);
    CHECK(said.back().find(std::string("best_chi2=") + best_text) != std::string::npos);
    CHECK(said.back().find("best=" + std::to_string(at[where][0]) + "," + std::to_string(at[where][1]) + "," + std::to_string(at[where][2])) != std::string::npos);
    const size_t done = said.back().find(" 16000 best_chi2=");
    CHECK(done != std::string::npos);  // every step counted, whatever the threads
    std::fclose(file);
}

void test_the_line_of_nested_sampling() {
    FILE* file = std::tmpfile();
    CHECK(file != nullptr);
    michi2::Progress nested("nested", 0.0, file);
    CHECK(!nested.on());
    michi2::Progress on("nested", 100.0, file);
    on.offer(52.3793, {3620});
    on.nested(2310, -34.2318, -2.1, 6400);
    on.nested(2311, -34.2, -2.0, 6401);  // too soon
    const std::vector<std::string> said = lines(written(file));
    CHECK(said.size() == 1);
    CHECK(said[0].find(" iteration=2310 logz=-34.2318 left=-2.1 evaluations=6400 best_chi2=52.3793 best=3620") != std::string::npos);
    CHECK(said[0].compare(0, strlen("michi2-core progress nested "), "michi2-core progress nested ") == 0);
    std::fclose(file);
}

}  // namespace

static void run_tests() {
    test_nothing_unless_asked();
    test_a_line_at_most_every_so_many_seconds();
    test_the_best_over_threads();
    test_the_line_of_nested_sampling();
}

TEST_MAIN()
