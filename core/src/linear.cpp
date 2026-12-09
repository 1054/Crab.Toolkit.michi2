#include "michi2/michi2.hpp"

#include <algorithm>
#include <cmath>

namespace michi2 {

// ---------------------------------------------------------------------------
// Least squares
// ---------------------------------------------------------------------------
namespace {
double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    return sum;
}



/// The weighted problem: columns divided by sigma, b = y / sigma.
struct Problem {
    std::vector<std::vector<double>> column;  // n columns of length m
    std::vector<double> b;
    std::vector<double> norm;                 // the length of each column
};

Problem weight(const std::vector<const double*>& columns, const std::vector<double>& y,
               const std::vector<double>& sigma) {
    const size_t m = y.size(), n = columns.size();
    if (sigma.size() != m) throw Error("solve: y and sigma differ in length");
    Problem p;
    p.b.resize(m);
    for (size_t i = 0; i < m; ++i) {
        if (!(sigma[i] > 0.0)) throw Error("solve: every error must be positive");
        p.b[i] = y[i] / sigma[i];
    }
    p.column.resize(n);
    p.norm.assign(n, 0.0);
    for (size_t j = 0; j < n; ++j) {
        p.column[j].resize(m);
        for (size_t i = 0; i < m; ++i) p.column[j][i] = columns[j][i] / sigma[i];
        p.norm[j] = std::sqrt(dot(p.column[j], p.column[j]));
    }
    return p;
}

/// `v` with its components along the orthonormal `basis` taken out.
void orthogonalise(std::vector<double>& v, const std::vector<std::vector<double>>& basis) {
    for (const std::vector<double>& q : basis) {
        const double overlap = dot(q, v);
        for (size_t i = 0; i < v.size(); ++i) v[i] -= overlap * q[i];
    }
}

/// Least squares over the columns `set`, by Gram-Schmidt.
///
/// Returns the coefficients (0 for the columns not in `set`). A column that is
/// a combination of the columns before it, within a relative 1e-12, adds
/// nothing: it is appended to `dependent` and gets the coefficient 0.
std::vector<double> gram_schmidt(const Problem& p, const std::vector<int>& set, std::vector<int>& dependent) {
    std::vector<std::vector<double>> q;      // orthonormal columns
    std::vector<std::vector<double>> r;      // r[i][k]: column k on q[i], k >= i
    std::vector<double> rhs;                 // b on q[i]
    std::vector<int> used;                   // the columns of `set` that are independent
    for (int j : set) {
        std::vector<double> v = p.column[size_t(j)];
        std::vector<double> row;
        for (size_t i = 0; i < q.size(); ++i) {
            row.push_back(dot(q[i], v));
            for (size_t m = 0; m < v.size(); ++m) v[m] -= row.back() * q[i][m];
        }
        const double norm = std::sqrt(dot(v, v));
        if (norm <= 1e-12 * p.norm[size_t(j)]) {
            dependent.push_back(j);
            continue;
        }
        for (double& value : v) value /= norm;
        row.push_back(norm);
        for (size_t i = 0; i < r.size(); ++i) r[i].push_back(row[i]);
        r.push_back(row);
        q.push_back(v);
        rhs.push_back(dot(v, p.b));
        used.push_back(j);
    }
    std::vector<double> s(p.column.size(), 0.0);
    for (size_t k = used.size(); k-- > 0;) {
        double value = rhs[k];
        for (size_t later = k + 1; later < used.size(); ++later) value -= r[k][later] * s[size_t(used[later])];
        s[size_t(used[k])] = value / r[k][k];
    }
    return s;
}

}  // namespace

double chi2_of(const std::vector<const double*>& columns, const std::vector<double>& a,
               const std::vector<double>& y, const std::vector<double>& sigma) {
    if (columns.size() != a.size() || y.size() != sigma.size()) throw Error("chi2_of: inconsistent lengths");
    double chi2 = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
        double model = 0.0;
        for (size_t j = 0; j < a.size(); ++j) model += a[j] * columns[j][i];
        const double r = (y[i] - model) / sigma[i];
        chi2 += r * r;
    }
    return chi2;
}

LinearSolution solve_ls(const std::vector<const double*>& columns, const std::vector<double>& y,
                        const std::vector<double>& sigma) {
    const Problem p = weight(columns, y, sigma);
    std::vector<int> set(p.column.size());
    for (size_t j = 0; j < set.size(); ++j) set[j] = int(j);
    std::vector<int> dependent;
    LinearSolution solution;
    solution.a = gram_schmidt(p, set, dependent);
    solution.chi2 = chi2_of(columns, solution.a, y, sigma);
    return solution;
}

LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma) {
    const Problem p = weight(columns, y, sigma);
    const size_t n = p.column.size(), m = y.size();
    if (n == 0) throw Error("solve_nnls: no columns");

    std::vector<char> passive(n, 0);  // the columns that are free to take a coefficient
    std::vector<char> blocked(n, 0);  // found useless or dependent at the current solution; not taken until it changes
    std::vector<double> x(n, 0.0);
    double chi2 = chi2_of(columns, x, y, sigma);
    // The best solution seen: the steps below are meant to lower chi2 at every
    // move, which in floating point they can fail to do on ill-conditioned
    // problems, so what is returned is the best one and not the last one.
    std::vector<double> best_x = x;
    double best_chi2 = chi2;

    std::vector<double> x_when_unblocked;
    bool unblocked_before = false;
    for (size_t iteration = 0; iteration < 32 * n + 32; ++iteration) {  // the bound only stops a cycle
        std::vector<double> residual = p.b;
        double model_scale = 0.0;  // of what was subtracted from the data
        for (size_t j = 0; j < n; ++j) {
            if (x[j] != 0.0) {
                for (size_t i = 0; i < m; ++i) residual[i] -= x[j] * p.column[j][i];
                model_scale += std::fabs(x[j]) * p.norm[j];
            }
        }
        // What every column still out could lower chi2 by, with the columns
        // that have a coefficient left free to readjust: the column is taken
        // orthogonal to those (a column nearly in their span has almost
        // nothing of its own left, and that remainder is what counts), and
        // the slope of the residual along the remainder is the gain, squared.
        // Slopes are relative to lengths, so components can differ by many
        // orders of magnitude (a stellar template next to a dust template)
        // without the decision depending on the units of either.
        std::vector<std::vector<double>> basis;  // orthonormal, of the columns with a coefficient
        for (size_t j = 0; j < n; ++j) {
            if (!passive[j]) continue;
            std::vector<double> v = p.column[j];
            orthogonalise(v, basis);
            const double norm = std::sqrt(dot(v, v));
            if (norm <= 1e-12 * p.norm[j]) continue;
            for (double& value : v) value /= norm;
            basis.push_back(v);
        }
        int best = -1;
        double best_slope = 0.0;
        for (size_t j = 0; j < n; ++j) {
            if (passive[j] || blocked[j] || p.norm[j] == 0.0) continue;
            std::vector<double> v = p.column[j];
            orthogonalise(v, basis);
            const double norm = std::sqrt(dot(v, v));
            if (norm <= 1e-12 * p.norm[j]) continue;  // a combination of the columns in use
            const double slope = dot(v, residual) / norm;
            if (slope > best_slope) {
                best_slope = slope;
                best = int(j);
            }
        }
        // Stop when the best slope is within the rounding noise. The residual
        // is a difference of numbers as large as the data and as large as the
        // terms of the model (which can be far larger than the data when
        // coefficients cancel), and the coefficients themselves are rounded:
        // the noise of a slope is of the order of machine epsilon times that
        // scale, S. A column taken in on a false pretence is put back out
        // below without the solution getting worse.
        const double scale = std::sqrt(dot(p.b, p.b)) + model_scale;
        if (best < 0 || best_slope <= 1e-13 * scale) {
            if (std::find(blocked.begin(), blocked.end(), 1) == blocked.end()) break;
            // Columns found useless may help again now that others have been
            // released: give them another chance, once for a given solution.
            if (unblocked_before && x == x_when_unblocked) break;
            x_when_unblocked = x;
            unblocked_before = true;
            std::fill(blocked.begin(), blocked.end(), 0);
            continue;
        }
        passive[size_t(best)] = 1;

        const auto keep_support = [&]() {  // the columns with a coefficient are the passive ones
            for (size_t j = 0; j < n; ++j) passive[j] = char(x[j] > 0.0);
        };
        for (;;) {  // keep the solution feasible
            std::vector<int> set;
            for (size_t j = 0; j < n; ++j) {
                if (passive[j]) set.push_back(int(j));
            }
            std::vector<int> dependent;
            const std::vector<double> s = gram_schmidt(p, set, dependent);
            if (!dependent.empty()) {  // combinations of the columns before them, within 1e-12
                for (int j : dependent) {
                    passive[size_t(j)] = 0;
                    blocked[size_t(j)] = 1;
                }
                continue;
            }
            // In exact arithmetic a column taken in because it lowers chi2 gets
            // a positive coefficient, and every move towards the least squares
            // solution lowers chi2. When that fails the least squares over
            // this set is numerically worthless: the column stays out, and the
            // solution as it is.
            const bool enters = passive[size_t(best)] && x[size_t(best)] == 0.0;
            bool feasible = true;
            for (int j : set) {
                if (s[size_t(j)] <= 0.0) feasible = false;
            }
            if (feasible) {
                const double trial = chi2_of(columns, s, y, sigma);
                if (trial < chi2) {  // also ends the zero steps of a floating point cycle
                    x = s;
                    chi2 = trial;
                    std::fill(blocked.begin(), blocked.end(), 0);  // a new solution: every column may help again
                } else {
                    blocked[size_t(best)] = 1;
                    keep_support();
                }
                break;
            }
            if (enters && s[size_t(best)] <= 0.0) {
                passive[size_t(best)] = 0;
                blocked[size_t(best)] = 1;
                continue;
            }
            // move x towards s as far as the constraint a >= 0 allows: up to
            // the first coefficient that would become negative
            std::vector<double> reach(n, INFINITY);  // how far of the way a coefficient with s <= 0 takes to reach 0
            double alpha = INFINITY;
            for (int j : set) {
                if (s[size_t(j)] <= 0.0) {
                    reach[size_t(j)] = x[size_t(j)] / (x[size_t(j)] - s[size_t(j)]);
                    alpha = std::min(alpha, reach[size_t(j)]);
                }
            }
            if (!std::isfinite(alpha)) alpha = 0.0;  // those coefficients are 0 already
            std::vector<double> moved = x;
            for (int j : set) moved[size_t(j)] += alpha * (s[size_t(j)] - x[size_t(j)]);
            const double moved_chi2 = chi2_of(columns, moved, y, sigma);
            if (!(moved_chi2 <= chi2)) {  // the least squares over this set was worthless
                blocked[size_t(best)] = 1;
                keep_support();
                break;
            }
            x = moved;
            chi2 = moved_chi2;
            // The coefficients that stopped the move are 0 now -- up to the
            // rounding of the step, which can leave 1e-17 where 0 must be: a
            // column held by such a remainder keeps its opposites out for good.
            // So they are set to 0 and released by the ratio that stopped it,
            // not by the value that is left.
            for (int j : set) {
                if (reach[size_t(j)] <= alpha * (1.0 + 1e-12)) {
                    x[size_t(j)] = 0.0;
                    passive[size_t(j)] = 0;
                }
            }
        }
        if (chi2 < best_chi2) {
            best_chi2 = chi2;
            best_x = x;
        }
    }
    LinearSolution solution;
    solution.a = best_x;
    solution.chi2 = best_chi2;
    return solution;
}

}  // namespace michi2
