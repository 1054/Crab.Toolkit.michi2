#include "michi2/michi2.hpp"
#include "michi2/gaussian.hpp"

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

/// The Cholesky factor of a symmetric positive matrix (row by row), false when it is not positive.
bool cholesky(const std::vector<double>& a, size_t n, std::vector<double>& l) {
    l.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = a[i * n + j];
            for (size_t k = 0; k < j; ++k) sum -= l[i * n + k] * l[j * n + k];
            if (i == j) {
                if (!(sum > 0.0)) return false;
                l[i * n + i] = std::sqrt(sum);
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    return true;
}

/// The least squares over some of the points only.
LinearSolution nnls_over(const std::vector<const double*>& columns, const std::vector<double>& y,
                         const std::vector<double>& sigma, const std::vector<size_t>& rows) {
    const size_t n = columns.size(), m = rows.size();
    std::vector<double> storage(n * m, 0.0);
    std::vector<const double*> part(n);
    std::vector<double> part_y(m), part_sigma(m);
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < m; ++k) storage[j * m + k] = columns[j][rows[k]];
        part[j] = storage.data() + j * m;
    }
    for (size_t k = 0; k < m; ++k) {
        part_y[k] = y[rows[k]];
        part_sigma[k] = sigma[rows[k]];
    }
    return solve_nnls(part, part_y, part_sigma);
}

/// The fit with upper limits by trying every subset of the limits as paid
/// for: the lowest point of the chi2 is the solution for one of the subsets,
/// so the lowest of them is it. For the rare case the loop in solve_nnls
/// does not settle.
LinearSolution limits_by_trying(const std::vector<const double*>& columns, const std::vector<double>& y,
                                const std::vector<double>& sigma, const std::vector<PointKind>& kind,
                                const std::vector<size_t>& limits, const std::vector<size_t>& fixed) {
    LinearSolution best;
    best.chi2 = INFINITY;
    const size_t count = limits.size();
    for (size_t mask = 0; mask < (size_t(1) << count); ++mask) {
        std::vector<size_t> rows = fixed;
        for (size_t k = 0; k < count; ++k) {
            if (mask & (size_t(1) << k)) rows.push_back(limits[k]);
        }
        LinearSolution trial = nnls_over(columns, y, sigma, rows);
        trial.chi2 = chi2_of(columns, trial.a, y, sigma, kind);
        if (trial.chi2 < best.chi2) best = trial;
    }
    return best;
}

}  // namespace

std::vector<double> model_of(const std::vector<const double*>& columns, const std::vector<double>& a, size_t points) {
    if (columns.size() != a.size()) throw Error("model_of: inconsistent lengths");
    std::vector<double> model(points, 0.0);
    for (size_t j = 0; j < columns.size(); ++j) {
        for (size_t i = 0; i < points; ++i) model[i] += a[j] * columns[j][i];
    }
    return model;
}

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

double chi2_of(const std::vector<const double*>& columns, const std::vector<double>& a,
               const std::vector<double>& y, const std::vector<double>& sigma, const std::vector<PointKind>& kind) {
    if (kind.empty()) return chi2_of(columns, a, y, sigma);
    if (kind.size() != y.size()) throw Error("chi2_of: y and kind differ in length");
    const std::vector<double> model = model_of(columns, a, y.size());
    double chi2 = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
        if (kind[i] == PointKind::Ignored) continue;
        const double above = (model[i] - y[i]) / sigma[i];
        // a limit costs nothing below it; a detection is the same with the sign of the residual kept
        const double r = kind[i] == PointKind::UpperLimit ? std::max(0.0, above) : (y[i] - model[i]) / sigma[i];
        chi2 += r * r;
    }
    return chi2;
}

LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma, const std::vector<PointKind>& kind) {
    const size_t m = y.size();
    if (columns.empty()) throw Error("solve_nnls: no columns");
    if (!kind.empty() && kind.size() != m) throw Error("solve_nnls: y and kind differ in length");
    const auto is = [&](size_t i, PointKind what) { return kind.size() == m && kind[i] == what; };
    std::vector<size_t> limits, fixed;  // the upper limits, and the detections
    for (size_t i = 0; i < m; ++i) {
        if (is(i, PointKind::Ignored)) continue;
        if (is(i, PointKind::UpperLimit)) limits.push_back(i);
        else fixed.push_back(i);
    }
    std::vector<char> pinned(m, 0);  // the limits paid for: treated as a target at the limit
    const auto fit = [&]() {
        std::vector<size_t> rows = fixed;
        for (size_t k : limits) {
            if (pinned[k]) rows.push_back(k);
        }
        return nnls_over(columns, y, sigma, rows);
    };
    if (limits.empty()) return fit();
    // A limit is paid for when the model is above it, and nothing below. The
    // chi2 is the least squares of the detections and of the limits paid for,
    // as long as the model is above the limits paid for and below the others;
    // so the set of limits paid for is changed until its own solution fits
    // that: a limit the model is above is paid for, one paid for that the
    // model is below is not.
    for (size_t iteration = 0; iteration < 4 * limits.size() + 8; ++iteration) {
        LinearSolution solution = fit();
        size_t add = m, drop = m;
        double most_above = 0.0, most_below = 0.0;
        for (size_t k : limits) {
            double model = 0.0, scale = std::fabs(y[k]);
            for (size_t j = 0; j < columns.size(); ++j) {
                model += solution.a[j] * columns[j][k];
                scale += std::fabs(solution.a[j] * columns[j][k]);
            }
            const double noise = 1e-12 * scale;  // what the rounding of the model amounts to
            const double above = (model - y[k]) / sigma[k];
            if (!pinned[k] && model - y[k] > noise && above > most_above) {
                add = k;
                most_above = above;
            }
            if (pinned[k] && y[k] - model > noise && -above > most_below) {
                drop = k;
                most_below = -above;
            }
        }
        if (add == m && drop == m) {
            solution.chi2 = chi2_of(columns, solution.a, y, sigma, kind);
            return solution;
        }
        if (add != m) pinned[add] = 1;
        else pinned[drop] = 0;
    }
    // not settled: too many limits to try them all
    if (limits.size() > 16) throw Error("solve_nnls: the fit with upper limits did not settle");
    return limits_by_trying(columns, y, sigma, kind, limits, fixed);
}

Marginal marginal_of(const std::vector<const double*>& columns, const std::vector<double>& y, const std::vector<double>& sigma,
                     const std::vector<PointKind>& kind, const std::vector<double>& prior_max, bool exact) {
    const size_t n = columns.size(), m = y.size();
    if (n == 0) throw Error("marginal_of: no columns");
    if (columns.size() != prior_max.size()) throw Error("marginal_of: an upper limit of the prior for every column is needed");
    if (y.size() != sigma.size() || (!kind.empty() && kind.size() != m)) throw Error("marginal_of: y, sigma and kind differ in length");
    for (size_t j = 0; j < n; ++j) {
        if (!(prior_max[j] > 0.0)) throw Error("marginal_of: the upper limit of the prior of every coefficient is above 0");
    }
    Marginal out;
    // The normal equations of the unconstrained fit, A a = g, over the points that count.
    std::vector<double> a(n * n, 0.0), g(n, 0.0), f(n, 0.0);
    for (size_t i = 0; i < m; ++i) {
        if (!kind.empty() && kind[i] == PointKind::Ignored) continue;
        if (!kind.empty() && kind[i] == PointKind::UpperLimit) {
            throw Error("marginal_of: the coefficients cannot be integrated out with an upper limit among the points (the likelihood is not Gaussian in them)");
        }
        if (!(sigma[i] > 0.0)) throw Error("marginal_of: every error must be positive");
        const double w = 1.0 / sigma[i];
        for (size_t j = 0; j < n; ++j) f[j] = columns[j][i] * w;
        const double b = y[i] * w;
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k <= j; ++k) a[j * n + k] += f[j] * f[k];
            g[j] += f[j] * b;
        }
    }
    // A column that is a combination of the others -- as solve_nnls sees it, within 1e-12 of its length -- leaves a direction the
    // data do not constrain: the integral over it is the prior's volume, not a Gaussian's, and nothing is had here.
    std::vector<double> l;
    if (!cholesky(a, n, l)) {
        out.degenerate = true;
        return out;
    }
    for (size_t j = 0; j < n; ++j) {
        if (!(l[j * n + j] > 1e-12 * std::sqrt(a[j * n + j]))) {
            out.degenerate = true;
            return out;
        }
    }
    // the unconstrained least squares, and its chi2 from the residuals (not from a difference of squares)
    std::vector<double> c(n, 0.0), at(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        double sum = g[i];
        for (size_t k = 0; k < i; ++k) sum -= l[i * n + k] * c[k];
        c[i] = sum / l[i * n + i];
    }
    for (size_t i = n; i-- > 0;) {
        double sum = c[i];
        for (size_t k = i + 1; k < n; ++k) sum -= l[k * n + i] * at[k];
        at[i] = sum / l[i * n + i];
    }
    double chi2 = 0.0;
    for (size_t i = 0; i < m; ++i) {
        if (!kind.empty() && kind[i] == PointKind::Ignored) continue;
        double residual = y[i];
        for (size_t j = 0; j < n; ++j) residual -= at[j] * columns[j][i];
        residual /= sigma[i];
        chi2 += residual * residual;
    }
    if (!std::isfinite(chi2)) {
        out.degenerate = true;  // the library has values in it that are not numbers
        return out;
    }
    // the covariance, (L L^T)^-1 = M^T M with M = L^-1: its square roots on the diagonal are the errors of the coefficients, and
    // itself over those is their correlation -- from the columns of M, each by its own length, so that it comes out positive
    std::vector<double> inverse(n * n, 0.0), unit(n * n, 0.0), sigma_of(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = i == j ? 1.0 : 0.0;
            for (size_t k = j; k < i; ++k) sum -= l[i * n + k] * inverse[k * n + j];
            inverse[i * n + j] = sum / l[i * n + i];
        }
    }
    for (size_t j = 0; j < n; ++j) {
        double square = 0.0;
        for (size_t i = j; i < n; ++i) square += inverse[i * n + j] * inverse[i * n + j];
        sigma_of[j] = std::sqrt(square);
        for (size_t i = j; i < n; ++i) unit[i * n + j] = inverse[i * n + j] / sigma_of[j];
    }
    std::vector<double> correlation(n * n, 0.0);
    for (size_t c0 = 0; c0 < n; ++c0) {
        for (size_t c1 = 0; c1 <= c0; ++c1) {
            double sum = 0.0;
            for (size_t i = c0; i < n; ++i) sum += unit[i * n + c0] * unit[i * n + c1];
            correlation[c0 * n + c1] = correlation[c1 * n + c0] = sum;
        }
    }
    // standardised: every coefficient by its error, from its least squares value
    std::vector<double> mean(n, 0.0), upper(n, 0.0);
    double log_gaussian = -0.5 * chi2 + 0.5 * double(n) * std::log(6.283185307179586);
    const double doubt = 1e-6;
    for (size_t j = 0; j < n; ++j) {
        mean[j] = at[j] / sigma_of[j];
        upper[j] = prior_max[j] / sigma_of[j];  // the upper end of the prior, in units of the error
        log_gaussian -= std::log(l[j * n + j]) + std::log(prior_max[j]);
        out.in_doubt += normal_below(-mean[j]) > 0.5 * doubt || normal_below(mean[j] - upper[j]) > 0.5 * doubt ? 1u : 0u;
    }
    // the bound: the Gaussian whole, times the least chance that one coefficient is within its bounds (all of them are, less often than that)
    double least = 1.0;
    for (size_t j = 0; j < n; ++j) {
        const double chance = normal_below(mean[j]) - normal_below(mean[j] - upper[j]);
        least = std::min(least, chance);
    }
    out.log_bound = least > 0.0 ? log_gaussian + std::log(least) : -INFINITY;
    if (!exact) return out;
    // exactly: the chance that all of them are within their bounds, for normal variables with these means and this correlation
    const Orthant box = box_probability(mean, correlation, upper, doubt);
    out.in_doubt = box.in_doubt;
    out.method = box.method;
    out.log_weight = box.probability > 0.0 ? log_gaussian + std::log(box.probability) : -INFINITY;
    return out;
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
