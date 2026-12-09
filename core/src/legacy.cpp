// The fit of michi2 v05, reproduced: Levenberg-Marquardt over all the
// coefficients, with the residual exactly as v05 computes it. It is not the
// constrained least squares: where a coefficient is clamped to 0 the fit can
// stop short of the optimum (solve_nnls gives that).

#include "michi2/michi2.hpp"

#include "minpack.h"  // the f2c-translated Minpack interface that v05 compiles against

#include <cmath>

namespace michi2 {

namespace {

/// What the residual needs. lmdif1 takes a plain function pointer, so the
/// problem is passed through a thread-local pointer.
struct LegacyProblem {
    const std::vector<const double*>* columns;
    const std::vector<double>* y;
    const std::vector<double>* yerr;
    const ConstraintSet* constraints;
};

thread_local LegacyProblem* legacy_problem = nullptr;

/// v05: fvec[i] = |sum_j a_j F_ji - y_i| / sigma_i, with a_j < 0 replaced by 0.
/// The clamping writes into the iterate itself, as it does in v05 (the working
/// coefficients there are an alias of the iterate), which is part of the
/// behaviour: the iterate never holds a negative coefficient.
void legacy_residual(const int* m, const int* n, const double* x, double* fvec, int*) {
    double* a = const_cast<double*>(x);
    for (int j = 0; j < *n; ++j) {
        if (x[j] < 0.0 || x[j] != x[j]) a[j] = 0.0;
    }
    const LegacyProblem& problem = *legacy_problem;
    for (int i = 0; i < *m; ++i) {
        // v05 evaluates the norm assignments for every data point, after the
        // clamping, with the coefficients carrying over from the data point
        // before: chained assignments give the first data point a different
        // model from the others.
        if (problem.constraints) problem.constraints->apply_norm_assignments(a, size_t(*n));
        double model = 0.0;
        for (int j = 0; j < *n; ++j) {
            const double value = (*problem.columns)[size_t(j)][size_t(i)];
            if (!std::isnan(value)) model += a[j] * value;  // v05 skips a NaN
        }
        const double residual = std::fabs(model - (*problem.y)[size_t(i)]);
        fvec[i] = problem.yerr->empty() ? residual : residual / (*problem.yerr)[size_t(i)];
    }
}

}  // namespace

LegacySolution solve_legacy_lm(const std::vector<const double*>& columns, const std::vector<double>& y,
                               const std::vector<double>& yerr, const ConstraintSet* constraints) {
    if (y.empty() || columns.empty()) throw Error("solve_legacy_lm: no columns or no data");
    const int m = int(y.size()), n = int(columns.size());
    if (yerr.size() != y.size()) throw Error("solve_legacy_lm: y and yerr differ in length");
    LegacySolution solution;
    // v05: the smaller of 1 and the ratios y_i / F_ji over the positive F_ji
    solution.a.assign(size_t(n), 1.0);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            const double value = columns[size_t(j)][size_t(i)];
            if (value > 0.0) {
                const double ratio = y[size_t(i)] / value;
                if (solution.a[size_t(j)] == 1.0) solution.a[size_t(j)] = ratio;
                if (ratio < solution.a[size_t(j)]) solution.a[size_t(j)] = ratio;
            }
        }
    }
    std::vector<double> fvec(size_t(m), 0.0);
    const double ftol = 1e-15;  // v05: "tolerance <TODO>"
    const int lwa = m * n + 16 * n + m;
    std::vector<double> wa(size_t(lwa), 0.0);
    std::vector<int> iwa(size_t(n), 0);
    LegacyProblem problem{&columns, &y, &yerr, constraints};
    LegacyProblem* const previous = legacy_problem;
    legacy_problem = &problem;
    lmdif1_(legacy_residual, &m, &n, solution.a.data(), fvec.data(), &ftol, &solution.info, iwa.data(), wa.data(), &lwa);
    legacy_problem = previous;
    solution.chi2 = 0.0;
    for (int i = 0; i < m; ++i) solution.chi2 += fvec[size_t(i)] * fvec[size_t(i)];
    return solution;
}

}  // namespace michi2
