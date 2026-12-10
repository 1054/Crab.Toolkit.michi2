// The search of michi2 v05: its pool of combinations, the rule by which it
// takes the next one, and what that rule does -- reproduced as it is.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <cmath>
#include <vector>

using namespace michi2;

namespace {

/// A library whose parameters have the given numbers of values; the value of
/// parameter k of a template is the index of that parameter.
Library library(std::vector<long> values) {
    Library lib;
    lib.path = "library";
    lib.nchan = 1;
    lib.npar = int(values.size());
    lib.npar_values = values;
    lib.ntpl = 1;
    for (long count : values) lib.ntpl *= count;
    lib.par_name.assign(values.size(), "PAR");
    lib.params.assign(size_t(lib.ntpl) * values.size(), 0.0);
    for (long t = 0; t < lib.ntpl; ++t) {
        for (size_t k = 0; k < values.size(); ++k) lib.params[size_t(t) * values.size() + k] = double(lib.subindex(t, int(k)));
    }
    return lib;
}

/// The draws of a search as given, in order.
struct Scripted : Random {
    std::vector<float> draws;
    std::vector<std::pair<float, float>> asked;  // the mean and the width of every normal draw
    float next() {
        if (draws.empty()) throw Error("script: no draw left");
        const float value = draws.front();
        draws.erase(draws.begin());
        return value;
    }
    long below(long) override { return long(next()); }
    float normal(float mean, float sigma) override {
        asked.emplace_back(mean, sigma);
        return next();
    }
};

using Combination = std::pair<long long, std::vector<long>>;

/// Take up to `trials` combinations, recording a chi2 of 1 for each.
std::vector<Combination> take(LegacySearch& search, long trials) {
    std::vector<Combination> taken;
    long long id = 0;
    std::vector<long> indices;
    while (search.next(trials, id, indices)) {
        taken.emplace_back(id, indices);
        search.record(1.0);
    }
    return taken;
}

/// Run a search of `trials` trials on the draws given, recording `chi2` one
/// entry per trial taken (1 for the trials past the entries given). Returns the
/// ids taken, and in `asked` the mean and the width of every normal draw.
std::vector<long long> scripted(const std::vector<Library>& libraries, ConstraintSet* constraints, long trials, std::vector<float> draws,
                                const std::vector<double>& chi2, std::vector<std::pair<float, float>>* asked = nullptr) {
    Scripted random;
    random.draws = draws;
    LegacySearch search(libraries, constraints, random);
    std::vector<long long> ids;
    long long id = 0;
    std::vector<long> indices;
    for (size_t trial = 0; search.next(trials, id, indices); ++trial) {
        ids.push_back(id);
        search.record(trial < chi2.size() ? chi2[trial] : 1.0);
    }
    if (asked) *asked = random.asked;
    return ids;
}

void test_loops() {
    // v05: a sampling from 1 up is a number of trials, below it a fraction of
    // the combinations, cut to a whole number
    CHECK(LegacySearch::loops(600, 427680) == 600);
    CHECK(LegacySearch::loops(1.0, 12) == 1);
    CHECK(LegacySearch::loops(0.8, 5576) == 4460);
    CHECK(LegacySearch::loops(0.5, 3) == 1);
    CHECK(LegacySearch::loops(0.1, 3) == 0);
}

void test_the_pool_without_constraints() {
    const std::vector<Library> libraries = {library({3}), library({4})};
    SeededRandom random(7);
    LegacySearch search(libraries, nullptr, random);
    CHECK(search.size() == 12);
    // every combination once, with the id v05 gives it: the first library
    // counts slowest
    const std::vector<Combination> taken = take(search, 12);
    CHECK(taken.size() == 12);
    std::vector<char> seen(12, 0);
    for (const Combination& combination : taken) {
        CHECK(combination.first == combination.second[0] * 4 + combination.second[1]);
        seen[size_t(combination.first)] = 1;
    }
    for (char entry : seen) CHECK(entry == 1);
    long long id = 0;
    std::vector<long> indices;
    CHECK(!search.next(12, id, indices));  // the pool is empty
}

void test_the_number_of_trials() {
    const std::vector<Library> libraries = {library({3}), library({4})};
    SeededRandom random(3);
    // v05 runs one trial more than the sampling asks for
    LegacySearch few(libraries, nullptr, random);
    CHECK(take(few, LegacySearch::loops(5, 12) + 1).size() == 6);
    // ... unless the pool runs out first
    LegacySearch many(libraries, nullptr, random);
    CHECK(take(many, LegacySearch::loops(100, 12) + 1).size() == 12);
}

void test_an_index_assignment() {
    const std::vector<Library> libraries = {library({3}), library({4})};
    SeededRandom random(1);
    // the second library takes the index of the first: only the pairs are left
    ConstraintSet same = ConstraintSet::parse({"LIB2_INDEX = LIB1_INDEX"}, 2, {1, 1});
    LegacySearch tied(libraries, &same, random);
    CHECK(tied.size() == 3);
    std::vector<char> pairs(3, 0);
    for (const Combination& combination : take(tied, 3)) {
        CHECK(combination.second[0] == combination.second[1]);
        pairs[size_t(combination.second[0])] = 1;
    }
    for (char pair : pairs) CHECK(pair == 1);
    // with something added: as many, other combinations
    ConstraintSet shifted = ConstraintSet::parse({"LIB2_INDEX = LIB1_INDEX + 1"}, 2, {1, 1});
    LegacySearch offset(libraries, &shifted, random);
    CHECK(offset.size() == 3);
    for (const Combination& combination : take(offset, 3)) CHECK(combination.second[1] == combination.second[0] + 1);
    // an assigned index has to be a template of its library (v05 would read past them)
    const std::vector<Library> smaller = {library({4}), library({3})};
    ConstraintSet outside = ConstraintSet::parse({"LIB2_INDEX = LIB1_INDEX"}, 2, {1, 1});
    CHECK_THROWS(LegacySearch search(smaller, &outside, random));
}

void test_conditions() {
    const std::vector<Library> libraries = {library({6})};
    SeededRandom random(1);
    ConstraintSet range = ConstraintSet::parse({"LIB1_PAR1 GE 3"}, 1, {1});
    LegacySearch filtered(libraries, &range, random);
    CHECK(filtered.size() == 3);
    for (const Combination& combination : take(filtered, 3)) CHECK(combination.second[0] >= 3);
    // a condition on a norm is not v05's to check when it builds the pool
    ConstraintSet norm = ConstraintSet::parse({"LIB1_NORM > 1"}, 1, {1});
    LegacySearch unfiltered(libraries, &norm, random);
    CHECK(unfiltered.size() == 6);
    // nothing left: an error, not an empty run
    ConstraintSet none = ConstraintSet::parse({"LIB1_PAR1 > 10"}, 1, {1});
    CHECK_THROWS(LegacySearch search(libraries, &none, random));
}

void test_the_draw() {
    const std::vector<Library> three = {library({3})}, four = {library({4})}, six = {library({6})}, two_parameters = {library({4, 1})};
    std::vector<std::pair<float, float>> asked;
    // nothing seen yet: any value
    CHECK(scripted(three, nullptr, 1, {2.0f}, {}) == std::vector<long long>({2}));
    // seen at one value: a normal draw a whole range wide, centred half a
    // step right of "the number of values not seen before the smallest chi2,
    // less one"
    CHECK(scripted(three, nullptr, 2, {2.0f, 7.7f}, {5.0}) == std::vector<long long>({2, 1}));  // the second by 7 % 3
    CHECK(asked.empty());
    scripted(three, nullptr, 2, {2.0f, 7.7f}, {5.0}, &asked);
    CHECK((asked == std::vector<std::pair<float, float>>({{1.5f, 3.0f}})));
    // the values not seen before the smallest chi2: [NaN 4 NaN] has one
    // before it, so the centre is 0; [5 4 NaN] has none, so it is -1
    scripted(three, nullptr, 3, {1.0f, 3.0f, 3.0f, 3.0f}, {4.0, 5.0, 4.0}, &asked);
    CHECK((asked == std::vector<std::pair<float, float>>({{0.5f, 3.0f}, {-0.5f, 3.0f}})));
    // a parameter with one value: the width is at least 3, the value always 0
    scripted(two_parameters, nullptr, 2, {3.0f, 0.0f, 2.0f, 0.0f}, {1.0, 1.0}, &asked);
    CHECK((asked == std::vector<std::pair<float, float>>({{2.5f, 4.0f}, {-0.5f, 3.0f}})));
    // a negative draw is another value: v05 takes the remainder of the int
    // after making it a size_t, so of 2^64 + the value. (2^64 is 1 modulo 3,
    // 4 modulo 6 and 0 modulo 4: -1 gives 0 of 3 and 3 of 6; -2 gives 2 of 4.)
    CHECK(scripted(three, nullptr, 2, {2.0f, -1.2f}, {5.0}) == std::vector<long long>({2, 0}));
    CHECK(scripted(three, nullptr, 2, {2.0f, -3.2f}, {5.0}) == std::vector<long long>({2, 1}));
    // of four values 2^64 is 0: -2 gives 2, -3 gives 1, -4 gives 0
    CHECK(scripted(four, nullptr, 2, {3.0f, -2.2f}, {5.0}) == std::vector<long long>({3, 2}));
    CHECK(scripted(four, nullptr, 2, {3.0f, -3.2f}, {5.0}) == std::vector<long long>({3, 1}));
    CHECK(scripted(four, nullptr, 2, {3.0f, -4.2f}, {5.0}) == std::vector<long long>({3, 0}));
    CHECK(scripted(six, nullptr, 2, {2.0f, -1.2f}, {5.0}) == std::vector<long long>({2, 3}));
    CHECK(scripted(six, nullptr, 2, {2.0f, -4.2f}, {5.0}) == std::vector<long long>({2, 0}));
    CHECK(scripted(six, nullptr, 2, {2.0f, -6.2f}, {5.0}) == std::vector<long long>({2, 4}));
}

void test_the_nearest_combination() {
    const std::vector<Library> libraries = {library({3}), library({6})};
    // the combination drawn itself when it is in the pool
    CHECK(scripted(libraries, nullptr, 1, {2.0f, 4.0f}, {}) == std::vector<long long>({16}));
    // of two as far, the one above; otherwise the nearer one. Take everything
    // but 2 and 10 out first: a draw of (a, b) is the combination 6a + b.
    std::vector<float> draws;
    for (int id = 0; id < 18; ++id) {
        if (id == 2 || id == 10) continue;
        draws.push_back(float(id / 6));
        draws.push_back(float(id % 6));
    }
    draws.push_back(1.0f);
    draws.push_back(0.0f);  // aims at 6: as far from 2 as from 10
    draws.push_back(0.0f);
    draws.push_back(5.0f);  // aims at 5: nearer to 2
    const std::vector<long long> ids = scripted(libraries, nullptr, 18, draws, {});
    CHECK(ids.size() == 18);
    CHECK(ids[16] == 10 && ids[17] == 2);
}

void test_a_library_with_an_assigned_index_biases_the_sampling() {
    // The shape of the configuration of the Arp220 fit: a first library that
    // cuts the pool into blocks (the stars), one with many templates (the warm
    // dust), one whose index is tied to it (the cold dust), and a last one with
    // six (the radio power law). v05 draws the tied library too (its worker
    // threads do not know that it is tied), so the aim has the two dust
    // libraries at two indices where the pool has them at one, and the nearest
    // combination is at the start or at the end of the range of the last
    // library, by which of the two drawn indices is the larger. Only when the
    // combination aimed at is gone does its neighbour do. In the 601 trials of
    // the frozen output of v05 the six power laws were taken 297, 1, 0, 0, 0
    // and 303 times.
    const std::vector<Library> libraries = {library({60}), library({40, 40}), library({1600}), library({6})};
    ConstraintSet tie = ConstraintSet::parse({"LIB3_INDEX = LIB2_INDEX"}, 4, {1, 2, 1, 1});
    SeededRandom random(1);
    LegacySearch search(libraries, &tie, random);
    CHECK(search.size() == 60 * 1600 * 6);
    std::vector<long> counts(6, 0);
    for (const Combination& combination : take(search, 600)) ++counts[size_t(combination.second[3])];
    CHECK(counts[0] > 250);
    CHECK(counts[5] > 250);
    CHECK(counts[1] + counts[2] + counts[3] + counts[4] < 15);
}

void test_walkers_on_one_pool() {
    const std::vector<Library> libraries = {library({3}), library({6})};
    // A walker on the pool of another is the search of v05 on what is left
    // of the pool, drawing from a generator of its own: with the same draws
    // it aims where the first aimed, and has the nearest combination left.
    Scripted first_draws, second_draws;
    first_draws.draws = {2.0f, 4.0f};
    second_draws.draws = {2.0f, 4.0f};
    LegacySearch first(libraries, nullptr, first_draws);
    LegacySearch second(first, second_draws);
    CHECK(first.size() == 18 && second.size() == 18);
    CHECK(first.left() == 18);
    long long id = 0;
    std::vector<long> indices;
    CHECK(first.next(1, id, indices) && id == 16);  // the combination (2, 4) drawn
    CHECK(first.left() == 17);
    CHECK(second.next(1, id, indices) && id == 17);  // 16 is gone; of two as near, the one above
    CHECK(second.left() == 16);
    // What a walker has seen is its own: the first remembers the chi2 it
    // recorded and draws around it, the second has seen nothing and draws
    // between the values.
    Scripted a, b;
    a.draws = {2.0f, 0.0f, 3.0f, 3.0f};
    b.draws = {0.0f, 0.0f};
    LegacySearch one(libraries, nullptr, a), two(one, b);
    CHECK(one.next(1, id, indices) && id == 12);
    one.record(1.0);
    CHECK(two.next(1, id, indices) && id == 0);
    CHECK(b.asked.empty());
    CHECK(one.next(2, id, indices));
    CHECK((a.asked == std::vector<std::pair<float, float>>({{1.5f, 3.0f}, {-0.5f, 6.0f}})));
    // Taking turns until the pool is empty: every combination once between
    // the two of them, none twice
    SeededRandom random(11), other(12);
    LegacySearch mine(libraries, nullptr, random), yours(mine, other);
    std::vector<char> seen(18, 0);
    bool more = true;
    while (more) {
        more = false;
        for (LegacySearch* walker : {&mine, &yours}) {
            if (!walker->next(18, id, indices)) continue;
            CHECK(!seen[size_t(id)]);
            seen[size_t(id)] = 1;
            walker->record(1.0);
            more = true;
        }
    }
    CHECK(mine.left() == 0 && yours.left() == 0);
    for (char entry : seen) CHECK(entry == 1);
}

void test_seeded_random() {
    // the same seed, the same numbers; another seed, others
    SeededRandom first(5), again(5), probe(5), other(6);
    bool same = true, differs = false;
    for (int i = 0; i < 200; ++i) {
        same = same && first.below(1000) == again.below(1000) && first.normal(0.0f, 1.0f) == again.normal(0.0f, 1.0f);
        differs = differs || probe.below(1000) != other.below(1000);
    }
    CHECK(same);
    CHECK(differs);
    // what the draws are meant to be
    std::vector<long> counts(7, 0);
    double sum = 0.0, squares = 0.0;
    const int draws = 50000;
    for (int i = 0; i < draws; ++i) {
        const long value = first.below(7);
        CHECK(value >= 0 && value < 7);
        ++counts[size_t(value)];
        const float normal = first.normal(-3.0f, 2.0f);
        sum += normal;
        squares += double(normal + 3.0f) * double(normal + 3.0f);
    }
    for (long count : counts) CHECK(count > 5000);
    const double mean = sum / draws, variance = squares / draws;
    CHECK(std::fabs(mean + 3.0) < 0.05);
    CHECK(std::fabs(variance - 4.0) < 0.1);
}

}  // namespace

static void run_tests() {
    test_loops();
    test_the_pool_without_constraints();
    test_the_number_of_trials();
    test_an_index_assignment();
    test_conditions();
    test_the_draw();
    test_the_nearest_combination();
    test_a_library_with_an_assigned_index_biases_the_sampling();
    test_walkers_on_one_pool();
    test_seeded_random();
}

TEST_MAIN()
