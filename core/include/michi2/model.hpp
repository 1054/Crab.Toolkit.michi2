// What is fitted, as the solvers see it.
#pragma once

#include "michi2/michi2.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace michi2 {

/// One template combination and what the fit makes of it.
struct State {
    std::vector<long> indices;   // the template of every library
    std::vector<double> a;       // the normalisation coefficient of every library, at the lowest chi2 with a >= 0; a tied one has the value of its constraint
    /// What the combination is worth, exp(-chi2 / 2): the lowest chi2 there is
    /// with a >= 0; or, the coefficients integrated out, that integral over
    /// their prior, as -2 ln of it (which need not be positive).
    double chi2 = 0.0;
    double profile_chi2 = 0.0;   // the lowest chi2 with a >= 0, at the coefficients `a`: the same as chi2 unless the coefficients are integrated out
    bool integrated = true;      // false: chi2 stands for an upper bound of what the combination is worth (a bound was asked for, or it is below the floor)
    unsigned in_doubt = 0;       // the coefficients integrated out: how many of them were within reach of the ends of their prior
    bool degenerate = false;     // the coefficients integrated out: the columns were a combination of each other, and the profile stood
};

/// What was done about the coefficients of the combinations that were fitted.
struct Integration {
    unsigned long long fitted = 0;          // the combinations fitted
    unsigned long long degenerate = 0;      // the coefficients integrated out: the columns were a combination of each other, and the profile stood
    unsigned long long integrated = 0;      // ...: integrated out, exactly
    unsigned long long bounded = 0;         // ...: a bound of their weight was had only
    unsigned long long in_doubt[4] = {0, 0, 0, 0};  // of every combination integrated out: how many coefficients were within reach of the ends of their prior (0, 1, 2, 3 or more)
    Integration& operator+=(const Integration& other);
};

/// A parameter of a library, and the values it has on the library: every
/// template holds one of them. The numbers ascending; a text parameter has
/// its texts in the order the templates first have them, and in `value` what
/// michi2 v05 makes of them.
struct Parameter {
    std::string name, unit;
    bool text = false;
    std::vector<double> value;
    std::vector<std::string> label;
    std::vector<long> slot;  // of every template: which of the values it holds
};

/// What became of a template combination that was asked about.
enum class Outcome {
    Fitted,    // it is allowed, and the state holds its fit
    Outside,   // an index assignment gives a template outside its library
    Rejected,  // a condition does not hold: one on indices or parameters, or one on the coefficients
    Failed,    // it is allowed, but the chi2 came out not a number: the library has values in it that are not
};

/// What is fitted: the libraries with the values of every template at every
/// point of the observation, the points and what kind each is, and the
/// constraints.
///
/// A solver searches over the templates of the `searched` libraries -- those
/// whose index no constraint fixes -- and asks an Evaluator about each
/// combination. The constraints are those of michi2 v05. An index assignment
/// gives a searched combination its templates in the other libraries; a
/// condition makes the combinations where it does not hold ones of no prior
/// at all. A norm assignment ties a coefficient to the others; it has to be
/// linear in them for a fit to be made this way (solve_legacy_lm is the fit
/// for the others).
///
/// What a combination is worth is its lowest chi2 with the coefficients 0 or
/// more (the profile), or -- with `prior_max` given, a model that integrates
/// the coefficients out -- the integral of exp(-chi2(a) / 2) over the flat
/// prior 0 <= a_j <= prior_max[j] of every free coefficient (a tied one has
/// no prior of its own and follows the others): the likelihood with the
/// coefficients integrated out, what a Bayesian fit of the templates is
/// built on. The points cannot be upper limits then (the likelihood would
/// not be Gaussian in the coefficients). A condition on a coefficient is
/// looked at where the profile has its lowest chi2, as without the
/// integration. The columns of a combination that are a combination of each
/// other cannot be integrated out: the profile stands for them.
///
/// Nothing in a Model changes after it is made: threads share one.
class Model {
public:
    /// `xnorm` maps an observed x to the frame of the library grid (1/(1+z)
    /// for wavelengths); it is also the variable z of the constraint
    /// expressions. `filters[k]`, when not null, is the response curve of
    /// point k: the point is synthetic photometry then. `prior_max`, when
    /// not empty, has an upper limit of the prior of the coefficient of
    /// every library, all above 0, and the coefficients are integrated out.
    Model(const std::vector<Library>& libraries, const Observation& obs, double xnorm,
          const std::vector<const FilterCurve*>& filters, const std::vector<std::string>& constraints,
          const std::vector<double>& prior_max = {});
    ~Model();
    Model(Model&&) noexcept;
    Model& operator=(Model&&) noexcept;
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;

    size_t nlib() const;
    size_t npoints() const;
    const std::vector<Library>& libraries() const;
    const Observation& observation() const;
    /// The constraints, as they were given.
    const std::vector<std::string>& constraints() const;
    /// Whether there are any.
    bool has_constraints() const;
    /// Whether the coefficients are integrated out.
    bool marginal() const;
    /// The upper limits of the prior of the coefficient of every library (empty unless they are integrated out).
    const std::vector<double>& prior_max() const;

    /// The libraries whose template no index assignment fixes, in order: what
    /// a solver searches over.
    const std::vector<size_t>& searched() const;
    /// How many templates each of them has.
    const std::vector<size_t>& widths() const;
    /// How many combinations of them there are, constraints or not: for an
    /// estimate -- exact up to 2^53, rounded above that on some processors.
    long double combinations() const;
    /// The same, exactly; an error when there are more than 2^62.
    unsigned long long count() const;
    /// The number of a combination of the searched libraries, from 0 to one
    /// less than combinations(): the first library varies slowest, the last
    /// one fastest. `decode` is the combination of a number.
    unsigned long long encode(const std::vector<long>& searched) const;
    void decode(unsigned long long number, std::vector<long>& searched) const;
    /// The parameters of a library with the values each has on it.
    const std::vector<Parameter>& parameters(size_t library) const;

    /// A constraint set of the caller's own (one is not for sharing), with z
    /// as given to the model.
    ConstraintSet own_constraints() const;

    /// The templates of a combination at the points of the observation: what
    /// the fit sees. One column per library, valid as long as the model is.
    void columns(const std::vector<long>& indices, std::vector<const double*>& columns) const;

    /// Whether a template combination is allowed before anything is fitted:
    /// it does not contradict an index assignment -- a library with an index
    /// assignment has the template that assignment gives, cut towards zero as
    /// in v05 -- and it satisfies every condition that is not on a
    /// coefficient. `constraints` must be the caller's own. It holds the
    /// combination afterwards.
    bool admitted(const std::vector<long>& indices, ConstraintSet& constraints) const;

    /// The fit of a combination: chi2 and coefficients, with a >= 0, the
    /// tied coefficients as their constraints say. With `constraints` (the
    /// caller's own, holding the combination) false when a condition on a
    /// coefficient does not hold. Without it every combination is fitted, as
    /// if there were no constraints at all. The chi2 can be not a number,
    /// when the library has values in it that are not: look at it.
    bool fit(const std::vector<long>& indices, ConstraintSet* constraints, State& state) const;
    /// The same, and with the coefficients integrated out: without `exact`
    /// only a bound of the weight is had (cheap), and `state.integrated` is
    /// false. The profile is had either way.
    bool fit(const std::vector<long>& indices, ConstraintSet* constraints, State& state, bool exact) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// A model read from files, and what it was read from.
struct LoadedModel {
    std::unique_ptr<Model> model;
    std::vector<std::unique_ptr<FilterCurve>> curves;  // keeps the filter curves in being
};

/// A model from its files: the observation (`read_observation`), the
/// libraries in any format (`read_library`), the list of filter curves of
/// michi2 v05 when `filter_file` is not empty (`read_filter_list`), and the
/// constraints in the syntax of v05. `stretch` maps an observed x to the
/// frame of the libraries (1/(1+z) for wavelengths) and is the variable z of
/// the constraint expressions.
LoadedModel read_model(const std::string& obs_file, const std::vector<std::string>& libraries, double stretch,
                       const std::string& filter_file = {}, const std::vector<std::string>& constraints = {},
                       const std::vector<double>& prior_max = {});

/// The fit of one thread. A ConstraintSet is not for sharing, so every thread
/// makes an Evaluator of its own; the model has to outlive it.
class Evaluator {
public:
    /// `remember`: in a model whose coefficients are integrated out, what was
    /// had exactly is kept by the number of the combination, and had from
    /// there when the combination is met again (for a chain, which comes back).
    explicit Evaluator(const Model& model, bool remember = false);

    /// The combination of the searched libraries given by `searched` (one
    /// template index per searched library, in their order): its templates in
    /// every library, and its fit. A combination is Outside when an index
    /// assignment gives a template outside its library, Rejected when a
    /// condition does not hold (one on a coefficient is looked at after the
    /// fit), Fitted otherwise. `state` is what the fit made of it then.
    Outcome evaluate(const std::vector<long>& searched, State& state) const;
    /// The same; without `exact`, what the combination is worth is only
    /// bounded -- `state.chi2` from below -- when the coefficients are
    /// integrated out: the profile is had all the same. Ask for it exactly
    /// when the bound says the combination may matter.
    Outcome evaluate(const std::vector<long>& searched, State& state, bool exact) const;

    const Model& model() const;
    /// The constraints of this thread, null when there are none.
    ConstraintSet* constraints() const;
    /// What was done about the coefficients of the combinations fitted so far.
    const Integration& integration() const;

private:
    const Model& model_;
    std::unique_ptr<ConstraintSet> constraints_;
    bool marginal_ = false, remember_ = false;
    mutable Integration integration_;  // the counts (mutable: to evaluate is to count)
    mutable std::unordered_map<unsigned long long, State> remembered_;
};

}  // namespace michi2
