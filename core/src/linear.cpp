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
    const size_t n = p.column.size();
    if (n == 0) throw Error("solve_nnls: no columns");

    std::vector<char> passive(n, 0);  // the columns that are free to take a coefficient
    std::vector<char> blocked(n, 0);  // dropped as dependent; skipped until the solution changes
    std::vector<double> x(n, 0.0);
    // At most a few dozen iterations per column; the bound only stops a cycle.
    std::vector<double> x_when_unblocked;
    bool unblocked_before = false;
    for (size_t iteration = 0; iteration < 32 * n + 32; ++iteration) {
        std::vector<double> residual = p.b;
        for (size_t j = 0; j < n; ++j) {
            if (x[j] != 0.0) {
                for (size_t i = 0; i < residual.size(); ++i) residual[i] -= x[j] * p.column[j][i];
            }
        }
        // The column along which chi2 decreases most, each column taken
        // relative to its own length: components can differ by many orders of
        // magnitude (a stellar template next to a dust template), and the
        // decision must not depend on the units of either. Stop when moving
        // along the best one changes chi2 by less than 1e-12 relative.
        int best = -1;
        double best_slope = 0.0;
        const double residual_length = std::sqrt(dot(residual, residual));
        for (size_t j = 0; j < n; ++j) {
            if (passive[j] || blocked[j] || p.norm[j] == 0.0) continue;
            const double slope = dot(p.column[j], residual) / p.norm[j];
            if (slope > best_slope) {
                best_slope = slope;
                best = int(j);
            }
        }
        if (best < 0 || best_slope <= 1e-12 * residual_length) {
            if (std::find(blocked.begin(), blocked.end(), 1) == blocked.end()) break;
            // Columns dropped as dependent may help again now that others have
            // been released: give them another chance, once for a given solution.
            if (unblocked_before && x == x_when_unblocked) break;
            x_when_unblocked = x;
            unblocked_before = true;
            std::fill(blocked.begin(), blocked.end(), 0);
            continue;
        }
        passive[size_t(best)] = 1;

        for (;;) {  // keep the solution feasible
            std::vector<int> set;
            for (size_t j = 0; j < n; ++j) {
                if (passive[j]) set.push_back(int(j));
            }
            std::vector<int> dependent;
            const std::vector<double> s = gram_schmidt(p, set, dependent);
            if (!dependent.empty()) {
                for (int j : dependent) {
                    passive[size_t(j)] = 0;
                    blocked[size_t(j)] = 1;
                    x[size_t(j)] = 0.0;
                }
                continue;
            }
            bool feasible = true;
            for (int j : set) {
                if (s[size_t(j)] <= 0.0) feasible = false;
            }
            if (feasible) {
                x = s;
                std::fill(blocked.begin(), blocked.end(), 0);  // a new solution: every column may help again
                break;
            }
            // move x towards s as far as the constraint a >= 0 allows
            double alpha = INFINITY;
            for (int j : set) {
                if (s[size_t(j)] <= 0.0) alpha = std::min(alpha, x[size_t(j)] / (x[size_t(j)] - s[size_t(j)]));
            }
            if (!std::isfinite(alpha)) alpha = 0.0;  // those coefficients are 0 already
            for (int j : set) {
                x[size_t(j)] += alpha * (s[size_t(j)] - x[size_t(j)]);
                if (s[size_t(j)] <= 0.0) {  // it has reached 0 (or was 0): release it
                    x[size_t(j)] = 0.0;
                    passive[size_t(j)] = 0;
                }
            }
        }
    }
    LinearSolution solution;
    solution.a = x;
    solution.chi2 = chi2_of(columns, x, y, sigma);
    return solution;
}

}  // namespace michi2
