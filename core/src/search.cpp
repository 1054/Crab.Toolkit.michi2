// The search of michi2 v05: its pool of template combinations and the rule by
// which it takes the next one. Reproduced as it is, quirks included -- that is
// what a legacy run is for; the tests say what the quirks are.

#include "michi2/michi2.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace michi2 {

/// The pool: what the walkers on it share. Not protected by a lock -- they
/// are to take from it on one thread.
struct LegacySearch::Impl {
    size_t nlib = 0;
    std::vector<long> count;                // templates per library
    std::vector<long long> weight;          // of a library's index in a pool id
    std::vector<std::vector<long>> stride;  // stride[j][k]: templates between two values of parameter k of library j
    std::vector<std::vector<long>> values;  // values[j][k]: how many values parameter k has
    size_t initial = 0;                     // the combinations there were
    std::vector<long long> ids;             // what is left of the pool, ascending
    std::vector<std::vector<long>> lists;   // the template indices of every combination left
};

/// What one walker has seen: chi2[j][k][v], the smallest chi2 of a combination
/// it took with parameter k of library j at value v; NaN if it took none.
struct LegacySearch::Memory {
    std::vector<std::vector<std::vector<double>>> chi2;
    long done = 0;                          // combinations this walker took
    std::vector<long> last;                 // the combination it took last
};

namespace {

/// v05: the value of a parameter to put into the combination to try. Around
/// the smallest chi2 seen so far for the parameter -- "around" being a normal
/// draw with a width of the whole range of values, so hardly around at all --
/// and with a centre that is not the index of that smallest chi2 but the
/// number of values not seen yet before it, less one. Nothing seen yet:
/// anywhere. A negative draw is taken modulo the number of values as v05 takes
/// it, the int having been made a size_t first: that gives another value, not
/// the negative of one.
long draw(Random& random, const std::vector<double>& seen) {
    double smallest = NAN;
    long centre = -1;
    size_t unseen = 0;
    for (size_t v = 0; v < seen.size(); ++v) {
        if (std::isnan(seen[v])) {
            ++unseen;
        } else if (std::isnan(smallest) || seen[v] < smallest) {
            smallest = seen[v];
            centre = long(unseen) - 1;
        }
    }
    if (std::isnan(smallest)) return random.below(long(seen.size()));
    const float radius = float(std::max<size_t>(seen.size(), 3));
    const float number = random.normal(float(centre) + 0.5f, radius);
    const int value = int(std::max(-2.0e9f, std::min(2.0e9f, number)));  // v05 converts without looking
    return long(size_t(static_cast<unsigned long long>(static_cast<long long>(value))) % seen.size());
}

/// v05: the combination still in the pool that is nearest to `target` (the
/// nearer one of the two about it; of two as near, the one above).
size_t nearest(const std::vector<long long>& ids, long long target) {
    const auto lower = std::lower_bound(ids.begin(), ids.end(), target);
    size_t at = lower == ids.end() ? ids.size() - 1 : size_t(lower - ids.begin());
    if (at > 0 && std::llabs(ids[at - 1] - target) < std::llabs(ids[at] - target)) --at;
    return at;
}

}  // namespace

LegacySearch::LegacySearch(const std::vector<Library>& libraries, ConstraintSet* constraints, Random& random)
    : impl_(std::make_shared<Impl>()), memory_(std::make_unique<Memory>()), random_(&random) {
    Impl& pool = *impl_;
    pool.nlib = libraries.size();
    if (pool.nlib == 0) throw Error("the search needs a library");
    std::vector<char> frozen(pool.nlib, 0);  // the index is assigned by a constraint
    pool.count.resize(pool.nlib);
    pool.weight.assign(pool.nlib, 1);
    pool.stride.resize(pool.nlib);
    pool.values.resize(pool.nlib);
    memory_->chi2.resize(pool.nlib);
    for (size_t j = 0; j < pool.nlib; ++j) {
        const Library& library = libraries[j];
        if (library.ntpl <= 0 || library.npar <= 0) throw Error(library.path + ": the search needs templates with parameters");
        pool.count[j] = library.ntpl;
        const size_t npar = size_t(library.npar);
        pool.stride[j].resize(npar);
        pool.values[j] = library.npar_values;
        memory_->chi2[j].resize(npar);
        for (size_t k = 0; k < npar; ++k) {
            pool.stride[j][k] = library.stride(int(k));
            memory_->chi2[j][k].assign(size_t(library.npar_values[k]), NAN);
        }
        frozen[j] = constraints && constraints->assigns_index(j) ? 1 : 0;
    }
    for (size_t j = pool.nlib; j-- > 0;) {
        if (j + 1 < pool.nlib) pool.weight[j] = pool.weight[j + 1] * pool.count[j + 1];
    }
    const auto pool_id = [&](const std::vector<long>& indices) {
        long long id = 0;
        for (size_t j = 0; j < pool.nlib; ++j) id += indices[j] * pool.weight[j];
        return id;
    };

    // The pool: every combination of the libraries whose index is not assigned,
    // the last of them changing fastest, with the assigned indices filled in
    // by the constraints and the combinations that pass the conditions kept.
    std::vector<size_t> turning;
    for (size_t j = 0; j < pool.nlib; ++j) {
        if (!frozen[j]) turning.push_back(j);
    }
    std::vector<long> indices(pool.nlib, 0);
    const auto advance = [&]() {
        for (size_t t = turning.size(); t-- > 0;) {
            const size_t j = turning[t];
            if (++indices[j] < pool.count[j]) return true;
            indices[j] = 0;
        }
        return false;
    };
    std::vector<std::pair<long long, std::vector<long>>> combinations;
    do {
        if (!constraints || adopt_state(*constraints, libraries, indices)) combinations.emplace_back(pool_id(indices), indices);
    } while (advance());
    if (combinations.empty()) throw Error("no template combination satisfies the constraints");
    // v05 relies on the ids coming out in order, which an assignment can undo;
    // the nearest one is looked for by bisection, so they are sorted here.
    std::stable_sort(combinations.begin(), combinations.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });
    pool.initial = combinations.size();
    pool.ids.reserve(combinations.size());
    pool.lists.reserve(combinations.size());
    for (auto& combination : combinations) {
        pool.ids.push_back(combination.first);
        pool.lists.push_back(std::move(combination.second));
    }
}

LegacySearch::LegacySearch(const LegacySearch& first, Random& random)
    : impl_(first.impl_), memory_(std::make_unique<Memory>()), random_(&random) {
    memory_->chi2.resize(impl_->nlib);
    for (size_t j = 0; j < impl_->nlib; ++j) {
        memory_->chi2[j].resize(impl_->values[j].size());
        for (size_t k = 0; k < impl_->values[j].size(); ++k) memory_->chi2[j][k].assign(size_t(impl_->values[j][k]), NAN);
    }
}

LegacySearch::~LegacySearch() = default;

size_t LegacySearch::size() const { return impl_->initial; }

size_t LegacySearch::left() const { return impl_->ids.size(); }

long LegacySearch::loops(double sampling, size_t pool) {
    return sampling >= 1.0 ? long(sampling) : long(sampling * double(pool));
}

bool LegacySearch::next(long trials, long long& id, std::vector<long>& indices) {
    Impl& pool = *impl_;
    if (memory_->done >= trials || pool.ids.empty()) return false;
    long long target = 0;
    for (size_t j = 0; j < pool.nlib; ++j) {
        // Every library is drawn, those with an assigned index too. v05 marks
        // them on the main thread's copy of the libraries, and its worker
        // threads read the libraries in again, unmarked. So the aim carries
        // the assigned index next to the index it is assigned from, and the
        // nearest combination sits at one end of the range of the last
        // library, by which of the two is the larger: that is what the fits
        // v05 makes of a configuration with an index constraint show.
        long long model = 0;
        for (size_t k = 0; k < pool.values[j].size(); ++k) model += pool.stride[j][k] * draw(*random_, memory_->chi2[j][k]);
        target += model * pool.weight[j];
    }
    const size_t at = nearest(pool.ids, target);
    id = pool.ids[at];
    indices = pool.lists[at];
    pool.ids.erase(pool.ids.begin() + std::ptrdiff_t(at));
    pool.lists.erase(pool.lists.begin() + std::ptrdiff_t(at));
    memory_->last = indices;
    ++memory_->done;
    return true;
}

void LegacySearch::record(double chi2) {
    if (memory_->last.size() != impl_->nlib) throw Error("record: the search has not taken a combination");
    for (size_t j = 0; j < impl_->nlib; ++j) {
        for (size_t k = 0; k < impl_->values[j].size(); ++k) {
            const long value = (memory_->last[j] / impl_->stride[j][k]) % impl_->values[j][k];
            double& smallest = memory_->chi2[j][k][size_t(value)];
            if (std::isnan(smallest) || chi2 < smallest) smallest = chi2;
        }
    }
}

}  // namespace michi2
