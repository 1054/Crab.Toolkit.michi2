#include "michi2/model.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace michi2 {

struct Model::Impl {
    std::vector<Library> libraries;
    Observation obs;
    double xnorm = 1.0;
    std::vector<std::string> expressions;
    std::vector<size_t> npar;
    // the value of every template of every library at every point of the observation: a library's matrix is ntpl * npoints, template-major
    std::vector<std::vector<double>> matrix;
    std::vector<size_t> searched;
    std::vector<size_t> widths;
    long double combinations = 0.0;
    std::vector<std::vector<Parameter>> parameters;
    std::vector<double> prior_max;  // of the coefficient of every library, when they are integrated out
};

Model::Model(const std::vector<Library>& libraries, const Observation& obs, double xnorm,
             const std::vector<const FilterCurve*>& filters, const std::vector<std::string>& constraints, const std::vector<double>& prior_max)
    : impl_(new Impl) {
    Impl& impl = *impl_;
    if (libraries.empty()) throw Error("a model needs a library");
    impl.libraries = libraries;
    impl.obs = obs;
    impl.xnorm = xnorm;
    impl.expressions = constraints;
    if (impl.obs.y.size() != impl.obs.x.size() || impl.obs.yerr.size() != impl.obs.x.size() ||
        (!impl.obs.kind.empty() && impl.obs.kind.size() != impl.obs.x.size())) {
        throw Error("a model needs an x, a y and an error per point");
    }
    if (!prior_max.empty()) {  // the coefficients are integrated out
        if (prior_max.size() != libraries.size()) throw Error("to integrate the coefficients out, an upper limit of the prior is needed for the coefficient of every library");
        for (size_t j = 0; j < prior_max.size(); ++j) {
            if (!(prior_max[j] > 0.0)) throw Error("the upper limit of the prior of coefficient " + std::to_string(j + 1) + " is above 0");
        }
        for (size_t i = 0; i < impl.obs.kind.size(); ++i) {
            if (impl.obs.kind[i] == PointKind::UpperLimit) {
                throw Error("the coefficients cannot be integrated out with upper limits among the points: the likelihood is not Gaussian in them");
            }
        }
        impl.prior_max = prior_max;
    }
    impl.combinations = 1.0;
    // the constraints are compiled once here to learn which libraries have their index fixed
    std::vector<char> fixed(libraries.size(), 0);
    if (!constraints.empty()) {
        impl.npar.resize(libraries.size());
        for (size_t j = 0; j < libraries.size(); ++j) impl.npar[j] = size_t(libraries[j].npar);
        const ConstraintSet set = ConstraintSet::parse(constraints, libraries.size(), impl.npar);
        for (size_t j = 0; j < libraries.size(); ++j) fixed[j] = set.assigns_index(j) ? 1 : 0;
    }
    impl.matrix.resize(libraries.size());
    for (size_t j = 0; j < libraries.size(); ++j) {
        const std::vector<Channel> channels = make_channels(libraries[j], impl.obs, xnorm, filters);
        impl.matrix[j] = channel_matrix(libraries[j], channels);
        if (!fixed[j]) {
            impl.searched.push_back(j);
            impl.widths.push_back(size_t(libraries[j].ntpl));
            impl.combinations *= static_cast<long double>(libraries[j].ntpl);
        }
    }
    if (impl.searched.empty()) throw Error("every library has its template fixed by an index assignment: there is nothing to search");

    // the parameters, each with the values it has on its library: grouped by
    // what the templates hold, which is right even where a header says
    // another order of the grid than the data have
    impl.parameters.resize(libraries.size());
    for (size_t j = 0; j < libraries.size(); ++j) {
        const Library& lib = impl.libraries[j];
        impl.parameters[j].resize(size_t(lib.npar));
        for (int k = 0; k < lib.npar; ++k) {
            Parameter& parameter = impl.parameters[j][size_t(k)];
            parameter.name = size_t(k) < lib.par_name.size() ? lib.par_name[size_t(k)] : "PAR" + std::to_string(k + 1);
            parameter.unit = size_t(k) < lib.par_unit.size() ? lib.par_unit[size_t(k)] : std::string();
            parameter.slot.assign(size_t(lib.ntpl), 0);
            bool texts = lib.param_text.size() == size_t(lib.ntpl) * size_t(lib.npar);
            for (long i = 0; i < lib.ntpl && texts; ++i) texts = !lib.text(i, k).empty();
            parameter.text = texts;
            if (texts) {
                for (long i = 0; i < lib.ntpl; ++i) {
                    const std::string& label = lib.text(i, k);
                    size_t at = 0;
                    while (at < parameter.label.size() && parameter.label[at] != label) ++at;
                    if (at == parameter.label.size()) {
                        parameter.label.push_back(label);
                        parameter.value.push_back(lib.par(i)[k]);
                    }
                    parameter.slot[size_t(i)] = long(at);
                }
            } else {
                std::vector<double> values;
                for (long i = 0; i < lib.ntpl; ++i) {
                    const double value = lib.par(i)[k];
                    if (!std::isfinite(value)) throw Error(lib.path + ": parameter " + parameter.name + " is not a number in every template");
                    values.push_back(value);
                }
                // ascending; every value once
                std::sort(values.begin(), values.end());
                values.erase(std::unique(values.begin(), values.end()), values.end());
                parameter.value = values;
                for (long i = 0; i < lib.ntpl; ++i) {
                    parameter.slot[size_t(i)] = long(std::lower_bound(values.begin(), values.end(), lib.par(i)[k]) - values.begin());
                }
            }
        }
    }
}

Model::~Model() = default;
Model::Model(Model&&) noexcept = default;
Model& Model::operator=(Model&&) noexcept = default;

size_t Model::nlib() const { return impl_->libraries.size(); }
size_t Model::npoints() const { return impl_->obs.x.size(); }
const std::vector<Library>& Model::libraries() const { return impl_->libraries; }
const Observation& Model::observation() const { return impl_->obs; }
const std::vector<std::string>& Model::constraints() const { return impl_->expressions; }
bool Model::has_constraints() const { return !impl_->expressions.empty(); }
bool Model::marginal() const { return !impl_->prior_max.empty(); }
const std::vector<double>& Model::prior_max() const { return impl_->prior_max; }
const std::vector<size_t>& Model::searched() const { return impl_->searched; }
const std::vector<size_t>& Model::widths() const { return impl_->widths; }
long double Model::combinations() const { return impl_->combinations; }

unsigned long long Model::count() const {
    unsigned long long count = 1;
    for (size_t width : impl_->widths) {
        if (count > ~0ull / static_cast<unsigned long long>(width)) throw Error("there are more than 1.8e19 combinations: they cannot be numbered");
        count *= static_cast<unsigned long long>(width);
    }
    if (count > (1ull << 62)) throw Error("there are more than 4.6e18 combinations: they cannot be numbered");
    return count;
}

unsigned long long Model::encode(const std::vector<long>& searched) const {
    if (searched.size() != impl_->searched.size()) throw Error("a combination of the searched libraries needs one template index per searched library");
    unsigned long long number = 0;
    for (size_t k = 0; k < searched.size(); ++k) {
        if (searched[k] < 0 || size_t(searched[k]) >= impl_->widths[k]) throw Error("template index out of range");
        number = number * static_cast<unsigned long long>(impl_->widths[k]) + static_cast<unsigned long long>(searched[k]);
    }
    return number;
}

void Model::decode(unsigned long long number, std::vector<long>& searched) const {
    searched.resize(impl_->widths.size());
    for (size_t k = searched.size(); k-- > 0;) {
        searched[k] = long(number % impl_->widths[k]);
        number /= impl_->widths[k];
    }
    if (number != 0) throw Error("decode: the number is not that of a combination");
}

const std::vector<Parameter>& Model::parameters(size_t library) const {
    if (library >= impl_->parameters.size()) throw Error("there is no such library");
    return impl_->parameters[library];
}

ConstraintSet Model::own_constraints() const {
    if (impl_->expressions.empty()) return ConstraintSet();
    ConstraintSet set = ConstraintSet::parse(impl_->expressions, impl_->libraries.size(), impl_->npar);
    set.state().z = impl_->xnorm;
    return set;
}

void Model::columns(const std::vector<long>& indices, std::vector<const double*>& columns) const {
    const size_t n = impl_->libraries.size(), m = npoints();
    if (indices.size() != n) throw Error("a combination needs one template index per library");
    columns.resize(n);
    for (size_t j = 0; j < n; ++j) {
        if (indices[j] < 0 || indices[j] >= impl_->libraries[j].ntpl) throw Error("template index out of range");
        columns[j] = impl_->matrix[j].data() + size_t(indices[j]) * m;
    }
}

bool Model::admitted(const std::vector<long>& indices, ConstraintSet& constraints) const {
    return load_state(constraints, impl_->libraries, indices) && constraints.satisfied(true);
}

bool Model::fit(const std::vector<long>& indices, ConstraintSet* constraints, State& state) const {
    return fit(indices, constraints, state, true);
}

bool Model::fit(const std::vector<long>& indices, ConstraintSet* constraints, State& state, bool exact) const {
    std::vector<const double*> columns;
    this->columns(indices, columns);
    LinearSolution solution;
    if (constraints) {
        solution = solve_nnls(columns, impl_->obs.y, impl_->obs.yerr, *constraints, impl_->obs.kind);
        constraints->state().norm = solution.a;
        if (!constraints->norms_satisfied()) return false;
    } else {
        solution = solve_nnls(columns, impl_->obs.y, impl_->obs.yerr, impl_->obs.kind);
    }
    state.indices.assign(indices.begin(), indices.end());
    state.a = std::move(solution.a);
    state.chi2 = solution.chi2;
    state.profile_chi2 = solution.chi2;
    state.integrated = true;
    state.in_doubt = 0;
    state.degenerate = false;
    if (impl_->prior_max.empty() || !std::isfinite(solution.chi2)) return true;

    // The coefficients integrated out: over the free ones (the tied ones
    // follow them, through the folded columns).
    const Folded folded = fold_ties(columns, impl_->obs.y, constraints);
    std::vector<double> prior_max(folded.free.size());
    for (size_t j = 0; j < folded.free.size(); ++j) prior_max[j] = impl_->prior_max[folded.free[j]];
    const Marginal marginal = marginal_of(folded.columns, folded.y, impl_->obs.yerr, impl_->obs.kind, prior_max, exact);
    if (marginal.degenerate) {  // nothing is had: the profile stands
        state.degenerate = true;
        return true;
    }
    state.in_doubt = marginal.in_doubt;
    state.chi2 = -2.0 * (exact ? marginal.log_weight : marginal.log_bound);
    state.integrated = exact;
    return true;
}

LoadedModel read_model(const std::string& obs_file, const std::vector<std::string>& libraries, double stretch,
                        const std::string& filter_file, const std::vector<std::string>& constraints, const std::vector<double>& prior_max) {
    LoadedModel loaded;
    Observation obs = read_observation(obs_file);
    std::vector<const FilterCurve*> filters;
    if (!filter_file.empty()) {
        const std::vector<std::string> files = read_filter_list(filter_file, obs.x.size());
        filters.assign(files.size(), nullptr);
        for (size_t k = 0; k < files.size(); ++k) {
            if (files[k].empty()) continue;
            loaded.curves.push_back(std::make_unique<FilterCurve>(read_filter_curve(files[k])));
            filters[k] = loaded.curves.back().get();
        }
    }
    std::vector<Library> read;
    for (const std::string& file : libraries) read.push_back(read_library(file));
    loaded.model = std::make_unique<Model>(read, obs, stretch, filters, constraints, prior_max);
    return loaded;
}

Integration& Integration::operator+=(const Integration& other) {
    fitted += other.fitted;
    degenerate += other.degenerate;
    integrated += other.integrated;
    bounded += other.bounded;
    for (size_t k = 0; k < 4; ++k) in_doubt[k] += other.in_doubt[k];
    return *this;
}

Evaluator::Evaluator(const Model& model, bool remember)
    : model_(model), constraints_(model.constraints().empty() ? nullptr : new ConstraintSet(model.own_constraints())), marginal_(model.marginal()),
      remember_(remember && model.marginal()) {}

Outcome Evaluator::evaluate(const std::vector<long>& searched, State& state) const { return evaluate(searched, state, true); }

Outcome Evaluator::evaluate(const std::vector<long>& searched, State& state, bool exact) const {
    const std::vector<size_t>& order = model_.searched();
    if (searched.size() != order.size()) throw Error("a combination of the searched libraries needs one template index per searched library");
    const bool keep = marginal_ && remember_ && exact;  // had exactly before?
    const unsigned long long number = keep ? model_.encode(searched) : 0;
    if (keep) {
        const auto found = remembered_.find(number);
        if (found != remembered_.end()) {  // fitted exactly before, and allowed
            state = found->second;
            return Outcome::Fitted;
        }
    }
    Outcome outcome;
    if (constraints_) {
        // the searched libraries at their places; the others get their index from the assignments
        state.indices.assign(model_.nlib(), 0);
        for (size_t k = 0; k < order.size(); ++k) state.indices[order[k]] = searched[k];
        switch (adopt(*constraints_, model_.libraries(), state.indices)) {
            case Adopted::Outside:
                return Outcome::Outside;
            case Adopted::Failed:
                return Outcome::Rejected;
            case Adopted::Adopted:
                break;
        }
        // the templates are in the state as adopt() leaves it: the assignments
        // are not made to agree with a combination, they have made it
        outcome = model_.fit(state.indices, constraints_.get(), state, exact) ? Outcome::Fitted : Outcome::Rejected;
    } else {
        outcome = model_.fit(searched, nullptr, state, exact) ? Outcome::Fitted : Outcome::Rejected;
    }
    // A fit whose chi2 is not a number is worth nothing to a solver. A weight of exactly 0 -- the coefficients integrated out -- is
    // worth nothing too, but the combination is fitted (chi2 is infinite then): it counts for what is allowed, and for nothing else.
    if (outcome == Outcome::Fitted && (std::isnan(state.chi2) || (std::isinf(state.chi2) && !marginal_))) return Outcome::Failed;
    if (outcome == Outcome::Fitted) {
        ++integration_.fitted;
        if (marginal_) {
            if (state.degenerate) {
                ++integration_.degenerate;
            } else if (exact) {
                ++integration_.integrated;
                ++integration_.in_doubt[std::min(size_t(state.in_doubt), size_t(3))];
                if (keep && remembered_.size() < 4000000ull) remembered_.emplace(number, state);
            } else {
                ++integration_.bounded;
            }
        }
    }
    return outcome;
}

const Model& Evaluator::model() const { return model_; }
ConstraintSet* Evaluator::constraints() const { return constraints_.get(); }
const Integration& Evaluator::integration() const { return integration_; }

}  // namespace michi2
