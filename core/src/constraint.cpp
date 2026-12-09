#include "michi2/michi2.hpp"

#include "exprtk.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <regex>

namespace michi2 {

struct ConstraintSet::Impl {
    std::vector<Constraint> constraints;
    ConstraintState state;
    exprtk::symbol_table<double> table;
    std::vector<std::unique_ptr<exprtk::expression<double>>> compiled;  // one per constraint, same order

    double value(size_t i) const { return compiled[i]->value(); }
};

namespace {

std::string trim(const std::string& text) {
    const char* blanks = " \t\r\n";
    const size_t first = text.find_first_not_of(blanks);
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(blanks) - first + 1);
}

std::string replace_all(const std::string& text, const std::string& pattern, const std::string& by) {
    return std::regex_replace(text, std::regex(pattern, std::regex::icase), by);
}

/// The expression as v05 reads it.
std::string normalise(const std::string& text) {
    std::string out = trim(text);
    const std::pair<const char*, const char*> words[] = {
        {"GE", ">="}, {"GT", ">"}, {"LE", "<="}, {"LT", "<"}, {"NE", "!="}, {"EQ", ":="}};
    for (const auto& word : words) out = replace_all(out, "\\b" + std::string(word.first) + "\\b", word.second);
    // a single '=' assigns; ==, <=, >=, != and := are left as they are
    out = std::regex_replace(out, std::regex(R"((^|[^<>!=:])=(?!=))"), "$1:=");
    // LIB3 PAR3, lib3par3, LIB3-NORM, LIB3_I ... all name the same variable
    out = replace_all(out, R"(\bLIB(\d+)[ _]?(INDEX|I)\b)", "LIB$1_INDEX");
    out = replace_all(out, R"(\bLIB(\d+)[ _]?(NORM|NORMALIZATION)\b)", "LIB$1_NORM");
    out = replace_all(out, R"(\bLIB(\d+)[ _]?PAR(\d+)\b)", "LIB$1_PAR$2");
    return out;
}

/// Whether v05 applies a condition when it builds its pool. v05 types a
/// constraint by its variables: any LIBn_INDEX makes it an INDEX constraint,
/// otherwise the first LIBn_ variable met decides between NORM and PAR. INDEX
/// and PAR conditions filter the pool; a NORM condition is handed to the fit,
/// where nothing comes of it. The text is normalised, so the names are plain.
bool filters_pool(const std::string& text) {
    if (std::regex_search(text, std::regex(R"(\bLIB\d+_INDEX\b)"))) return true;
    std::smatch first;
    if (!std::regex_search(text, first, std::regex(R"(\bLIB\d+_(NORM|PAR\d+)\b)"))) {
        return true;  // no library variable: v05 checks it at every trial, to the same effect
    }
    return first[1].str() != "NORM";
}

/// Which variable an assignment assigns: "LIBn_INDEX" or "LIBn_NORM".
std::smatch assignment_target(const std::string& text, const std::string& original) {
    std::smatch target;
    if (!std::regex_match(text, target, std::regex("LIB([1-9][0-9]*)_(INDEX|NORM)"))) {
        throw Error("constraint \"" + original + "\": an assignment must assign to LIBn_INDEX or LIBn_NORM");
    }
    return target;
}

}  // namespace

ConstraintSet::ConstraintSet() : impl_(new Impl) {}
ConstraintSet::~ConstraintSet() = default;
ConstraintSet::ConstraintSet(ConstraintSet&&) noexcept = default;

const std::vector<ConstraintSet::Constraint>& ConstraintSet::constraints() const { return impl_->constraints; }
ConstraintState& ConstraintSet::state() { return impl_->state; }
const ConstraintState& ConstraintSet::state() const { return impl_->state; }

ConstraintSet ConstraintSet::parse(const std::vector<std::string>& expressions, size_t nlib,
                                   const std::vector<size_t>& npar) {
    if (npar.size() != nlib) throw Error("constraints: one parameter count per library is needed");
    ConstraintSet set;
    Impl& impl = *set.impl_;
    // The symbol table refers to these variables: size them here and never resize them again.
    impl.state.index.assign(nlib, 0.0);
    impl.state.norm.assign(nlib, 0.0);
    impl.state.param.assign(nlib, {});
    for (size_t j = 0; j < nlib; ++j) {
        std::vector<double>& param = impl.state.param[j];
        param.assign(std::max<size_t>(npar[j], 1), 0.0);
        const std::string prefix = "LIB" + std::to_string(j + 1) + "_";
        impl.table.add_variable(prefix + "INDEX", impl.state.index[j]);
        impl.table.add_variable(prefix + "NORM", impl.state.norm[j]);
        for (size_t k = 0; k < param.size(); ++k) {
            impl.table.add_variable(prefix + "PAR" + std::to_string(k + 1), param[k]);
        }
    }
    impl.table.add_variable("z", impl.state.z);
    impl.table.add_constants();

    exprtk::parser<double> parser;
    for (const std::string& original : expressions) {
        const std::string text = normalise(original);
        if (text.empty()) throw Error("constraint: an empty expression");
        Constraint constraint;
        constraint.text = text;
        const size_t assign = text.find(":=");
        if (assign != std::string::npos) {
            const std::smatch target = assignment_target(trim(text.substr(0, assign)), original);
            constraint.lib = std::stoi(target.str(1)) - 1;
            if (size_t(constraint.lib) >= nlib) {
                throw Error("constraint \"" + original + "\": there is no library " + target.str(1));
            }
            constraint.kind = target.str(2) == "INDEX" ? Kind::IndexAssign : Kind::NormAssign;
        } else {
            constraint.kind = Kind::Predicate;
            constraint.filters_pool = filters_pool(text);
        }
        auto compiled = std::make_unique<exprtk::expression<double>>();
        compiled->register_symbol_table(impl.table);
        if (!parser.compile(text, *compiled)) {
            throw Error("constraint \"" + original + "\" (read as \"" + text + "\"): " + parser.error());
        }
        impl.compiled.push_back(std::move(compiled));
        impl.constraints.push_back(std::move(constraint));
    }
    return set;
}

void ConstraintSet::apply_index_assignments() const {
    Impl& impl = *impl_;
    for (size_t i = 0; i < impl.constraints.size(); ++i) {
        if (impl.constraints[i].kind == Kind::IndexAssign) {
            impl.state.index[size_t(impl.constraints[i].lib)] = impl.value(i);
        }
    }
}

bool ConstraintSet::satisfied(bool pool_only) const {
    Impl& impl = *impl_;
    for (size_t i = 0; i < impl.constraints.size(); ++i) {
        const Constraint& constraint = impl.constraints[i];
        if (constraint.kind != Kind::Predicate) continue;
        if (pool_only && !constraint.filters_pool) continue;
        if (!(impl.value(i) > 0.0)) return false;
    }
    return true;
}

bool ConstraintSet::assigns_index(size_t lib) const {
    for (const Constraint& constraint : impl_->constraints) {
        if (constraint.kind == Kind::IndexAssign && size_t(constraint.lib) == lib) return true;
    }
    return false;
}

void ConstraintSet::apply_norm_assignments(double* norm, size_t) const {
    Impl& impl = *impl_;
    for (size_t i = 0; i < impl.constraints.size(); ++i) {
        if (impl.constraints[i].kind != Kind::NormAssign) continue;
        // as v05 does: an expression sees the coefficients as they are now,
        // including those the assignments before it have set
        std::copy(norm, norm + impl.state.norm.size(), impl.state.norm.begin());
        norm[size_t(impl.constraints[i].lib)] = impl.value(i);
    }
}

void ConstraintSet::apply_norm_assignments(std::vector<double>& norm) const {
    apply_norm_assignments(norm.data(), norm.size());
}

bool ConstraintSet::norms_are_linear(std::vector<std::vector<double>>& coefficient,
                                     std::vector<double>& constant) const {
    Impl& impl = *impl_;
    const size_t n = impl.state.norm.size();
    std::vector<size_t> assigned;
    std::vector<char> is_assigned(n, 0);
    for (size_t i = 0; i < impl.constraints.size(); ++i) {
        if (impl.constraints[i].kind == Kind::NormAssign) {
            assigned.push_back(i);
            is_assigned[size_t(impl.constraints[i].lib)] = 1;
        }
    }
    coefficient.assign(n, std::vector<double>(n, 0.0));
    constant.assign(n, 0.0);
    // The values of the assigned norms for given free norms: the assignments
    // are evaluated one after the other, each one seeing the coefficients set
    // so far.
    const auto values_of = [&](const std::vector<double>& free, std::vector<double>& out) {
        std::vector<double> norm(free);
        for (size_t k : assigned) norm[size_t(impl.constraints[k].lib)] = 0.0;
        out.clear();
        for (size_t k : assigned) {
            impl.state.norm = norm;
            const double value = impl.value(k);
            out.push_back(value);
            norm[size_t(impl.constraints[k].lib)] = value;
        }
    };
    std::vector<double> zero(n, 0.0), at(n, 0.0), base, moved, both;
    values_of(zero, base);
    std::vector<double> scale = base;
    for (size_t k = 0; k < assigned.size(); ++k) {
        constant[size_t(impl.constraints[assigned[k]].lib)] = base[k];
        scale[k] = std::max(1.0, std::fabs(base[k]));
    }
    for (size_t j = 0; j < n; ++j) {
        std::fill(at.begin(), at.end(), 0.0);
        at[j] = 1.0;
        values_of(at, moved);
        if (is_assigned[j]) continue;  // an assigned norm is not an input: the assignments set it
        for (size_t k = 0; k < assigned.size(); ++k) {
            coefficient[size_t(impl.constraints[assigned[k]].lib)][j] = moved[k] - base[k];
        }
    }
    // linear: the value for u + v is the sum of the values for u and v, less the constant
    for (size_t a = 0; a < n; ++a) {
        if (is_assigned[a]) continue;
        for (size_t b = a + 1; b < n; ++b) {
            if (is_assigned[b]) continue;
            std::fill(at.begin(), at.end(), 0.0);
            at[a] = 3.0;  // not 1: an error proportional to the value would cancel with 1
            at[b] = 2.0;
            values_of(at, both);
            for (size_t k = 0; k < assigned.size(); ++k) {
                const size_t lib = size_t(impl.constraints[assigned[k]].lib);
                const double expected = base[k] + 3.0 * coefficient[lib][a] + 2.0 * coefficient[lib][b];
                if (!(std::fabs(both[k] - expected) <= 1e-9 * scale[k] + 1e-12 * std::fabs(expected))) return false;
            }
        }
    }
    return true;
}

bool set_state(ConstraintSet& constraints, const std::vector<Library>& libraries, const std::vector<long>& indices) {
    ConstraintState& state = constraints.state();
    if (indices.size() != libraries.size() || libraries.size() != state.index.size()) {
        throw Error("set_state: one library and one index per component are needed");
    }
    for (size_t j = 0; j < libraries.size(); ++j) {
        if (indices[j] < 0 || indices[j] >= libraries[j].ntpl) throw Error("set_state: template index out of range");
        state.index[j] = double(indices[j]);
    }
    constraints.apply_index_assignments();
    for (size_t j = 0; j < libraries.size(); ++j) {
        if (state.index[j] != double(indices[j])) return false;  // contradicts an index assignment
        const double* param = libraries[j].par(indices[j]);
        for (size_t k = 0; k < size_t(libraries[j].npar); ++k) state.param[j][k] = param[k];
    }
    std::fill(state.norm.begin(), state.norm.end(), 0.0);
    return constraints.satisfied();
}

bool adopt_state(ConstraintSet& constraints, const std::vector<Library>& libraries, std::vector<long>& indices) {
    ConstraintState& state = constraints.state();
    if (indices.size() != libraries.size() || libraries.size() != state.index.size()) {
        throw Error("adopt_state: one library and one index per component are needed");
    }
    for (size_t j = 0; j < libraries.size(); ++j) {
        // the libraries with an assigned index keep what they had, as in v05: the
        // assignments come next and set them
        if (constraints.assigns_index(j)) continue;
        if (indices[j] < 0 || indices[j] >= libraries[j].ntpl) throw Error("adopt_state: template index out of range");
        state.index[j] = double(indices[j]);
    }
    constraints.apply_index_assignments();
    for (size_t j = 0; j < libraries.size(); ++j) {
        if (!constraints.assigns_index(j)) continue;
        const double value = state.index[j];
        const long assigned = long(value);  // truncated towards zero, as v05 does
        if (!(value >= 0.0) || assigned < 0 || assigned >= libraries[j].ntpl) {
            throw Error("an index assignment gives LIB" + std::to_string(j + 1) + "_INDEX the value " + std::to_string(value) +
                        ", but the library has " + std::to_string(libraries[j].ntpl) + " templates");
        }
        indices[j] = assigned;
    }
    for (size_t j = 0; j < libraries.size(); ++j) {
        const double* param = libraries[j].par(indices[j]);
        for (size_t k = 0; k < size_t(libraries[j].npar); ++k) state.param[j][k] = param[k];
    }
    std::fill(state.norm.begin(), state.norm.end(), 0.0);
    return constraints.satisfied(true);
}

LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma, const ConstraintSet& constraints) {
    const size_t n = columns.size(), m = y.size();
    if (n != constraints.state().norm.size()) throw Error("solve_nnls: one column per library is needed");
    std::vector<char> is_assigned(n, 0);
    for (const auto& constraint : constraints.constraints()) {
        if (constraint.kind == ConstraintSet::Kind::NormAssign) is_assigned[size_t(constraint.lib)] = 1;
    }
    LinearSolution solution;
    if (std::find(is_assigned.begin(), is_assigned.end(), 1) == is_assigned.end()) {  // nothing is tied
        solution = solve_nnls(columns, y, sigma);
        constraints.apply_norm_assignments(solution.a);
        solution.chi2 = chi2_of(columns, solution.a, y, sigma);
        return solution;
    }
    std::vector<std::vector<double>> coefficient;
    std::vector<double> constant;
    if (!constraints.norms_are_linear(coefficient, constant)) {
        throw Error("solve_nnls: a tied norm is not linear in the others; only solve_legacy_lm can fit this");
    }
    // model = sum over free j of a_j (F_j + sum_k c_kj F_k) + sum_k c_k0 F_k
    std::vector<double> y_shifted(y);
    std::vector<double> storage(n * m, 0.0);
    std::vector<const double*> free_columns;
    std::vector<size_t> free;
    for (size_t k = 0; k < n; ++k) {
        if (is_assigned[k]) {
            for (size_t i = 0; i < m; ++i) y_shifted[i] -= constant[k] * columns[k][i];
        }
    }
    for (size_t j = 0; j < n; ++j) {
        if (is_assigned[j]) continue;
        for (size_t i = 0; i < m; ++i) {
            double value = columns[j][i];
            for (size_t k = 0; k < n; ++k) {
                if (is_assigned[k]) value += coefficient[k][j] * columns[k][i];
            }
            storage[j * m + i] = value;
        }
        free.push_back(j);
        free_columns.push_back(storage.data() + j * m);
    }
    if (free.empty()) throw Error("solve_nnls: every coefficient is tied");
    const LinearSolution partial = solve_nnls(free_columns, y_shifted, sigma);
    solution.a.assign(n, 0.0);
    for (size_t j = 0; j < free.size(); ++j) solution.a[free[j]] = partial.a[j];
    constraints.apply_norm_assignments(solution.a);
    solution.chi2 = chi2_of(columns, solution.a, y, sigma);
    return solution;
}

}  // namespace michi2
