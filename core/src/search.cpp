// The search of michi2 v05: its pool of template combinations and the rule by
// which it takes the next one. Reproduced as it is, quirks included -- that is
// what a legacy run is for; the tests say what the quirks are.

#include "michi2/michi2.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace michi2 {

struct LegacySearch::Impl {
    size_t nlib = 0;
    std::vector<long> count;                // templates per library
    std::vector<long long> weight;          // of a library's index in a pool id
    std::vector<std::vector<long>> stride;  // stride[j][k]: templates between two values of parameter k of library j
    std::vector<std::vector<long>> values;  // values[j][k]: how many values parameter k has
    std::vector<char> frozen;               // the index is assigned by a constraint
    size_t initial = 0;                     // the combinations there were
    std::vector<long long> ids;             // the pool, ascending
    std::vector<std::vector<long>> lists;   // the template indices of every pool id
    // chi2[j][k][v]: the smallest chi2 of a combination with parameter k of library j at value v; NaN if none was taken
    std::vector<std::vector<std::vector<double>>> chi2;
    long done = 0;                          // combinations taken
    std::vector<long> last;                 // the combination taken last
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
    : impl_(new Impl), random_(&random) {
    Impl& impl = *impl_;
    impl.nlib = libraries.size();
    if (impl.nlib == 0) throw Error("the search needs a library");
    impl.count.resize(impl.nlib);
    impl.weight.assign(impl.nlib, 1);
    impl.stride.resize(impl.nlib);
    impl.values.resize(impl.nlib);
    impl.chi2.resize(impl.nlib);
    impl.frozen.assign(impl.nlib, 0);
    for (size_t j = 0; j < impl.nlib; ++j) {
        const Library& library = libraries[j];
        if (library.ntpl <= 0 || library.npar <= 0) throw Error(library.path + ": the search needs templates with parameters");
        impl.count[j] = library.ntpl;
        const size_t npar = size_t(library.npar);
        impl.stride[j].resize(npar);
        impl.values[j] = library.npar_values;
        impl.chi2[j].resize(npar);
        for (size_t k = 0; k < npar; ++k) {
            impl.stride[j][k] = library.stride(int(k));
            impl.chi2[j][k].assign(size_t(library.npar_values[k]), NAN);
        }
        impl.frozen[j] = constraints && constraints->assigns_index(j) ? 1 : 0;
    }
    for (size_t j = impl.nlib; j-- > 0;) {
        if (j + 1 < impl.nlib) impl.weight[j] = impl.weight[j + 1] * impl.count[j + 1];
    }
    const auto pool_id = [&](const std::vector<long>& indices) {
        long long id = 0;
        for (size_t j = 0; j < impl.nlib; ++j) id += indices[j] * impl.weight[j];
        return id;
    };

    // The pool: every combination of the libraries whose index is not assigned,
    // the last of them changing fastest, with the assigned indices filled in
    // by the constraints and the combinations that pass the conditions kept.
    std::vector<size_t> turning;
    for (size_t j = 0; j < impl.nlib; ++j) {
        if (!impl.frozen[j]) turning.push_back(j);
    }
    std::vector<long> indices(impl.nlib, 0);
    const auto advance = [&]() {
        for (size_t t = turning.size(); t-- > 0;) {
            const size_t j = turning[t];
            if (++indices[j] < impl.count[j]) return true;
            indices[j] = 0;
        }
        return false;
    };
    std::vector<std::pair<long long, std::vector<long>>> pool;
    do {
        if (!constraints || adopt_state(*constraints, libraries, indices)) pool.emplace_back(pool_id(indices), indices);
    } while (advance());
    if (pool.empty()) throw Error("no template combination satisfies the constraints");
    // v05 relies on the ids coming out in order, which an assignment can undo;
    // the nearest one is looked for by bisection, so they are sorted here.
    std::stable_sort(pool.begin(), pool.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    impl.initial = pool.size();
    impl.ids.reserve(pool.size());
    impl.lists.reserve(pool.size());
    for (auto& entry : pool) {
        impl.ids.push_back(entry.first);
        impl.lists.push_back(std::move(entry.second));
    }
}

LegacySearch::~LegacySearch() = default;

size_t LegacySearch::size() const { return impl_->initial; }

long LegacySearch::loops(double sampling, size_t pool) {
    return sampling >= 1.0 ? long(sampling) : long(sampling * double(pool));
}

bool LegacySearch::next(long trials, long long& id, std::vector<long>& indices) {
    Impl& impl = *impl_;
    if (impl.done >= trials || impl.ids.empty()) return false;
    long long target = 0;
    for (size_t j = 0; j < impl.nlib; ++j) {
        // Every library is drawn, those with an assigned index too. v05 marks
        // them on the main thread's copy of the libraries, and its worker
        // threads read the libraries in again, unmarked. So the aim carries
        // the assigned index next to the index it is assigned from, and the
        // nearest combination sits at one end of the range of the last
        // library, by which of the two is the larger: that is what the fits
        // v05 makes of a configuration with an index constraint show.
        long long model = 0;
        for (size_t k = 0; k < impl.chi2[j].size(); ++k) model += impl.stride[j][k] * draw(*random_, impl.chi2[j][k]);
        target += model * impl.weight[j];
    }
    const size_t at = nearest(impl.ids, target);
    id = impl.ids[at];
    indices = impl.lists[at];
    impl.ids.erase(impl.ids.begin() + std::ptrdiff_t(at));
    impl.lists.erase(impl.lists.begin() + std::ptrdiff_t(at));
    impl.last = indices;
    return true;
}

void LegacySearch::record(double chi2) {
    Impl& impl = *impl_;
    if (impl.last.size() != impl.nlib) throw Error("record: the search has not taken a combination");
    for (size_t j = 0; j < impl.nlib; ++j) {
        for (size_t k = 0; k < impl.chi2[j].size(); ++k) {
            const long value = (impl.last[j] / impl.stride[j][k]) % impl.values[j][k];
            double& smallest = impl.chi2[j][k][size_t(value)];
            if (std::isnan(smallest) || chi2 < smallest) smallest = chi2;
        }
    }
    ++impl.done;
}

}  // namespace michi2
