// MiChi2 core: reading libraries and observations, mapping observation points
// onto library channels, and solving for the normalisation coefficients.
//
// The conventions of michi2 v05 are kept where they define the numbers:
// the ASCII library format, and the rule that gives a template's value at an
// observation point.

#pragma once

#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "michi2/random.hpp"

namespace michi2 {

class ConstraintSet;

/// Anything that prevents a run: a file that cannot be read, a bad argument.
struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

/// A library of templates: `ntpl` templates, each with `nchan` values on a
/// common grid `x`, and `npar` parameters per template.
struct Library {
    std::string path;
    long nchan = 0;  // NVAR1 in the ASCII header
    long ntpl = 0;   // NVAR2
    int npar = 0;    // NPAR

    std::vector<double> x;        // nchan values, from the first template
    std::vector<long> order;      // the grid points by increasing x (the grid need not be sorted)
    std::vector<double> values;   // ntpl * nchan values, template-major
    std::vector<double> params;   // ntpl * npar values, template-major
    /// The parameters that are not numbers throughout -- the name of a
    /// species, say -- as the file had them, template-major like `params`;
    /// empty for a parameter whose values all are numbers. What michi2 v05
    /// makes of a text is in `params` all the same (0, as a rule).
    std::vector<std::string> param_text;

    std::vector<std::string> par_name;  // TPARn
    std::vector<std::string> par_unit;  // from the unit line of the header, when there is one
    std::vector<long> npar_values;      // NPARn: how many values parameter n has
    /// The values of every parameter. The first parameter varies fastest: the
    /// parameter values of template t are par_values[k][subindex(t, k)].
    std::vector<std::vector<double>> par_values;

    std::vector<std::string> column_name;  // the last two lines of the header: the names of the
    std::vector<std::string> column_unit;  // columns (the channel, the values, every parameter) and their units
    std::map<std::string, std::string> header;  // every "KEY = value" of the header
    /// The header as the ASCII library had it, one entry per '#' line without
    /// the '#' and without blanks at either end: what tells a reader what the
    /// numbers mean. Kept as it is by every format, so that a library written
    /// back as ASCII has its header again. A library made from nothing has
    /// none, and one is written for it when it is written as ASCII.
    std::vector<std::string> header_lines;
    double xmin = 0.0;
    double xmax = 0.0;

    /// The parameters of every row of the library where they are not the same
    /// on every row of a template -- in the ASCII format a row is a channel of
    /// a template: the name of a species, the optical depth and the excitation
    /// temperature of a line in a library of line ladders. Template-major and
    /// then by channel: ntpl * nchan * npar values, as `params` holds those of
    /// the first row of every template. Empty when the parameters of a
    /// template are the same on every row of it (as a rule): then every row
    /// has `params`.
    std::vector<double> row_params;
    /// For a parameter that is a text on the rows and not the same on every
    /// row of a template, its text on every row (ntpl * nchan, in the order of
    /// `row_params`); an empty vector for every other parameter, and the whole
    /// empty with `row_params`. Where a parameter's vector is empty, its text
    /// on every row is the template's (`text`).
    std::vector<std::vector<std::string>> row_text;

    const double* row(long t) const { return values.data() + t * nchan; }
    const double* par(long t) const { return params.data() + t * npar; }
    /// The text of parameter k of template t, when that parameter is text.
    const std::string& text(long t, int k) const { return param_text[size_t(t) * size_t(npar) + size_t(k)]; }
    bool has_rows() const { return !row_params.empty(); }
    /// The parameters of row `i` of template `t`, when the library has them for every row.
    const double* row_par(long t, long i) const { return row_params.data() + (size_t(t) * size_t(nchan) + size_t(i)) * size_t(npar); }
    /// Whether parameter k is a text that is not the same on every row of a template.
    bool text_on_rows(int k) const { return has_rows() && !row_text[size_t(k)].empty(); }
    /// The text of parameter k on row `i` of template `t`: its own there when it has one, else the template's.
    const std::string& word(long t, long i, int k) const {
        return text_on_rows(k) ? row_text[size_t(k)][size_t(t) * size_t(nchan) + size_t(i)] : text(t, k);
    }
    /// Whether parameter k is a text anywhere, on the rows or on the templates.
    bool is_text(int k) const {
        if (text_on_rows(k)) return true;
        for (long t = 0; t < ntpl; ++t) {
            if (!text(t, k).empty()) return true;
        }
        return false;
    }
    /// How far apart two templates are that hold consecutive values of parameter k:
    /// the product of the numbers of values of the parameters that vary faster.
    long stride(int k) const;
    /// Which of the values of parameter k the template t holds.
    long subindex(long t, int k) const { return (t / stride(k)) % npar_values[k]; }
};

/// How the templates are kept in a file of the new formats. Float64 is what
/// an ASCII library gives, to the last bit. Float32 takes half the room and
/// is within 6e-8 of every value (relative); what is below 1.2e-38 becomes 0
/// there, and what is above 3.4e38 is refused.
enum class Precision { Float64, Float32 };

/// What every reader works out once it has the numbers (the order of the
/// grid, the values on the grid of the parameters), with the checks that the
/// sizes agree and that the grid multiplies up to the templates. In a library
/// that has its parameters for every row, the parameters of a template are
/// made those of its first row.
void finish_library(Library& library, const std::string& name);

/// For every parameter of a library that has its parameters for every row:
/// whether it is not the same on every row of a template. False for all of
/// them in any other library. These are the parameters the FITS and the HDF5
/// format keep in ROWS (docs/library_format.md); every row has the others
/// from PARAMS.
std::vector<bool> row_parameters(const Library& library);

/// Read a library in the ASCII format of michi2 v05.
Library read_ascii_library(std::istream& stream, const std::string& name);
/// Read and write the FITS and the HDF5 format of a library (the layout is
/// in docs/library_format.md).
Library read_fits_library(const std::string& path);
void write_fits_library(const Library& library, const std::string& path, Precision precision);
Library read_hdf5_library(const std::string& path);
void write_hdf5_library(const Library& library, const std::string& path, Precision precision);
/// What format a library is in, told by the first bytes of the file: "ascii",
/// "fits", "fits.gz" or "hdf5"; "" when there is no such file.
std::string library_format(const std::string& path);
/// What the header lines of a library say that is not so: the shape and the
/// parameters they describe against those the library has. Empty when the
/// library has no header lines or they agree.
std::vector<std::string> header_problems(const Library& library);
/// Whether this build of the core reads and writes the FITS (HDF5) format.
bool have_fits();
bool have_hdf5();
/// Read a library in any format the core knows; the file says which it is
/// (the ASCII format, FITS, a gzipped FITS, HDF5).
Library read_library(const std::string& path);
/// Write the library in the ASCII format of michi2 v05.
void write_ascii_library(const Library& library, std::ostream& stream, const std::string& name);
/// Write the library in the format the end of the path asks for: .fits or
/// .fits.gz, .h5 or .hdf5, anything else the ASCII format. An existing file
/// is replaced.
void write_library(const Library& library, const std::string& path, Precision precision = Precision::Float64);

/// What an observed point is: a detection; an upper limit (y is the limit,
/// yerr its error); or a point to leave out of the fit.
enum class PointKind { Detection, UpperLimit, Ignored };

/// Observed values: `x` in the frame of the observation file, `y` and `yerr`,
/// and what every point is.
struct Observation {
    std::vector<double> x, y, yerr;
    std::vector<PointKind> kind;
};

/// Read an observation file: three columns (x, y, error) with '#' comments,
/// and whatever else after them (a band, a reference). A y written as
/// "<limit" is an upper limit. A header line "# flag column N" says that
/// column N holds, for every point, what it is: d (a detection), u (an upper
/// limit) or i (ignored) -- in words too: detection, upper, limit, ignored.
/// A point is a detection unless one of these says otherwise.
Observation read_observation(const std::string& path);
Observation read_observation(std::istream& stream, const std::string& name);

/// A response curve: `x` in the frame of the observation file, transmission `y`.
struct FilterCurve {
    std::vector<double> x, y;
};

FilterCurve read_filter_curve(const std::string& path);
FilterCurve read_filter_curve(std::istream& stream, const std::string& name);

/// The filter curves of the points of an observation, from a list file of
/// michi2 v05: one row per point, its second column the file of the curve.
/// A point without one has "none" there. A curve not named from the root is
/// taken relative to the list file, as in v05. A list with another number of
/// rows than the observation has points is an error: v05 ignores it without a
/// word, and every fit made with its standard filter list was made without
/// filters. Returns the file of the curve of every point, empty where none.
std::vector<std::string> read_filter_list(const std::string& path, size_t points);
std::vector<std::string> read_filter_list(std::istream& stream, const std::string& name, size_t points);

/// How the value of a template at one observation point is obtained from the
/// template's values on the library grid.
struct Channel {
    enum class Kind { Zero, Point, Filter } kind = Kind::Zero;
    /// Point: the value is w0 * y[j0] + w1 * y[j1] (w1 is 0 for an exact match).
    long j0 = 0, j1 = 0;
    double w0 = 0.0, w1 = 0.0;
    /// Filter: sum(y[i] * weight[i]) / sum(weight[i]) over the grid points with
    /// a weight; when `filtered` is false the curve does not overlap the grid
    /// and the Point rule is used instead.
    std::vector<double> weight;
    bool filtered = false;
};

/// Map every observation point onto the library grid, with the rule of michi2 v05.
///
/// `xnorm` converts an observed x to the frame of the library grid (1/(1+z) for
/// wavelengths); `filters[k]`, when not null, is the response curve of point k.
/// A point outside the grid gets the value 0. Inside the grid the template
/// value is taken at the grid point, or linearly interpolated between the two
/// neighbouring grid points. With a filter curve that overlaps the grid, the
/// value is the response-weighted mean of the template over the grid.
std::vector<Channel> make_channels(const Library& library, const Observation& obs, double xnorm,
                                   const std::vector<const FilterCurve*>& filters = {});

/// The value of a template at one observation point.
double channel_value(const Channel& channel, const double* y);

/// The values of every template at every observation point: ntpl * nchan_obs,
/// template-major.
std::vector<double> channel_matrix(const Library& library, const std::vector<Channel>& channels);

/// A natural cubic spline through (x, y), evaluated at the points `at`;
/// 0 outside [x.front(), x.back()].
std::vector<double> natural_spline(const std::vector<double>& x, const std::vector<double>& y,
                                   const std::vector<double>& at);

/// Normalisation coefficients and the chi-square of the model they give.
struct LinearSolution {
    std::vector<double> a;
    double chi2 = 0.0;
};

/// Least squares, chi2 = sum_i ((y_i - sum_j a_j F_ji) / sigma_i)^2, with a_j >= 0.
///
/// `columns[j][i]` is the value of component j at observation point i. The
/// solution is exact for columns that are (nearly) proportional to each other:
/// such a component gets the coefficient 0 when it adds nothing.
LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma);

/// The same without the constraint a_j >= 0.
LinearSolution solve_ls(const std::vector<const double*>& columns, const std::vector<double>& y,
                        const std::vector<double>& sigma);

/// chi2 of a given set of coefficients.
double chi2_of(const std::vector<const double*>& columns, const std::vector<double>& a,
               const std::vector<double>& y, const std::vector<double>& sigma);

/// The model, sum over j of a_j * column j, at `points` points.
std::vector<double> model_of(const std::vector<const double*>& columns, const std::vector<double>& a, size_t points);

/// chi2 of given coefficients with the points as `kind` says: a detection
/// counts ((y - model) / sigma)^2; an upper limit nothing while the model is
/// at or below it, and ((model - y) / sigma)^2 above it; an ignored point
/// nothing. `kind` may be empty: every point is a detection then.
double chi2_of(const std::vector<const double*>& columns, const std::vector<double>& a,
               const std::vector<double>& y, const std::vector<double>& sigma, const std::vector<PointKind>& kind);

/// The least squares of the chi2 above, with a >= 0: the same as
/// solve_nnls where every point is a detection, and the point where that
/// chi2 is lowest when some are upper limits (it is a convex problem, and
/// its lowest point can be above a limit, the limit being paid for at
/// ((model - limit) / sigma)^2).
LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma, const std::vector<PointKind>& kind);

/// The same, with the tied norms of `constraints` expressed through the free
/// ones. The state of `constraints` must hold the current template combination.
/// Tied norms that are not linear in the others cannot be fitted this way;
/// solve_legacy_lm can.
LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma, const ConstraintSet& constraints);

/// The same with upper limits and ignored points among them.
LinearSolution solve_nnls(const std::vector<const double*>& columns, const std::vector<double>& y,
                          const std::vector<double>& sigma, const ConstraintSet& constraints, const std::vector<PointKind>& kind);

/// The fit with the tied norms of `constraints` folded into the free ones:
/// model = sum over the free j of a_j * column j + constant, where a free
/// library's column has those of the tied libraries added to it through the
/// coefficients of their ties, and the constant is what the ties add whatever
/// the free norms are. The tied norms have to be linear in the free ones: an
/// error otherwise. `constraints` null: nothing is tied and the columns are
/// those given.
struct Folded {
    std::vector<double> storage;         // the columns, free * points
    std::vector<const double*> columns;  // into `storage`: they move with it; a copy would not do
    std::vector<size_t> free;            // which of the libraries the columns are
    std::vector<double> y;               // the data less the constant
    Folded() = default;
    Folded(const Folded&) = delete;
    Folded& operator=(const Folded&) = delete;
    Folded(Folded&&) noexcept = default;
    Folded& operator=(Folded&&) noexcept = default;
};
Folded fold_ties(const std::vector<const double*>& columns, const std::vector<double>& y, const ConstraintSet* constraints);

/// The coefficients of a fit integrated out: the integral of exp(-chi2(a) / 2)
/// over 0 <= a_j <= prior_max[j] -- the likelihood of the points as it is,
/// Gaussian in the coefficients --, divided by the volume of that prior.
struct Marginal {
    double log_weight = -INFINITY;  // the logarithm of it
    double log_bound = -INFINITY;   // an upper bound of that: the Gaussian whole, times the least chance that one coefficient is within its bounds
    unsigned in_doubt = 0;          // how many coefficients had a chance of more than 1e-6 of being outside [0, prior_max]
    unsigned method = 0;            // how the chance that all of them are within their bounds was had (Orthant::method)
    bool degenerate = false;        // the columns are a combination of each other (within 1e-12, as solve_nnls sees it): no Gaussian to integrate, and nothing is had
};
/// `columns`, `y`, `sigma` and `kind` as for solve_nnls (the ignored points are
/// left out; an upper limit among them is an error: the likelihood is not
/// Gaussian in the coefficients then), `prior_max` one upper limit per column,
/// all above 0. Without `exact` only the bound is had: that is cheap, and it is
/// all that is needed to see that a combination is worth nothing.
Marginal marginal_of(const std::vector<const double*>& columns, const std::vector<double>& y, const std::vector<double>& sigma,
                     const std::vector<PointKind>& kind, const std::vector<double>& prior_max, bool exact);

/// The fit of michi2 v05: Levenberg-Marquardt (cminpack lmdif1) over all the
/// coefficients, negative ones clamped to 0 inside the residual, the norm
/// assignments applied inside the residual. A tied coefficient takes no part
/// in the fit: the residual gives it the value of its constraint at every
/// data point, and that is what is returned, as in v05. The fit is not the
/// constrained least squares: where a coefficient is clamped it can stop short
/// of the optimum (solve_nnls is the optimum).
/// The state of `constraints` (when given) must hold the current templates.
struct LegacySolution {
    std::vector<double> a;
    double chi2 = 0.0;
    int info = 0;  // the termination flag of lmdif1
};
LegacySolution solve_legacy_lm(const std::vector<const double*>& columns, const std::vector<double>& y,
                               const std::vector<double>& yerr, const ConstraintSet* constraints);

// ---------------------------------------------------------------------------
// Constraints
// ---------------------------------------------------------------------------
/// The values that constraint expressions use: the state of a fit.
struct ConstraintState {
    std::vector<double> index;                // template index of every library
    std::vector<double> norm;                 // normalisation coefficient of every library
    std::vector<std::vector<double>> param;   // param[j][k]: parameter k of the current template of library j
    double z = 0.0;                           // the variable z of the expressions: see the commands for what v05 puts there
};

/// The constraints of a fit, in the expression syntax of michi2 v05.
///
/// exprtk expressions over the variables LIBn_INDEX, LIBn_NORM, LIBn_PARk and
/// z, of three kinds:
///   LIBn_INDEX := ...   fixes the template index of library n
///   LIBn_NORM := ...    ties the coefficient of library n to the others and to
///                       the parameters of the current templates
///   a condition         that a template combination has to satisfy (> 0)
/// As in v05, a single '=' assigns, and the words GE, GT, LE, LT, NE, EQ stand
/// for >=, >, <=, <, !=, :=. Not thread-safe: every thread needs its own.
class ConstraintSet {
public:
    enum class Kind { IndexAssign, NormAssign, Predicate };
    struct Constraint {
        Kind kind;
        int lib = -1;              // the library whose index or norm is assigned
        std::string text;          // the expression as it was compiled
        bool filters_pool = false; // a condition: whether v05 applies it when it builds its pool
    };

    static ConstraintSet parse(const std::vector<std::string>& expressions, size_t nlib,
                               const std::vector<size_t>& npar);
    ConstraintSet();
    ~ConstraintSet();
    ConstraintSet(ConstraintSet&&) noexcept;
    ConstraintSet(const ConstraintSet&) = delete;
    ConstraintSet& operator=(const ConstraintSet&) = delete;

    const std::vector<Constraint>& constraints() const;
    ConstraintState& state();
    const ConstraintState& state() const;

    /// Evaluate the index assignments in order, into state().index.
    void apply_index_assignments() const;
    /// True when every condition holds for the state: all of them, or only
    /// those that v05 applies when it builds its pool (a condition on a norm is
    /// left to the fit there, where it does nothing).
    bool satisfied(bool pool_only = false) const;
    /// True when every condition on a norm holds for the state: those v05
    /// does not apply when it builds its pool. The norms of the state are the
    /// coefficients to look at.
    bool norms_satisfied() const;
    /// Whether an index assignment assigns the index of library `lib`.
    bool assigns_index(size_t lib) const;
    /// Evaluate the norm assignments in order: `norm` holds the coefficients on
    /// entry and the tied ones on exit.
    void apply_norm_assignments(std::vector<double>& norm) const;
    void apply_norm_assignments(double* norm, size_t n) const;
    /// Whether every tied norm is linear in the free ones, and then its
    /// coefficients: norm[k] = constant[k] + sum over free j of coefficient[k][j] * norm[j].
    bool norms_are_linear(std::vector<std::vector<double>>& coefficient, std::vector<double>& constant) const;

    /// The pairs of parameters two libraries are held equal by a condition of the exact form
    /// "LIBa_PARc == LIBb_PARd" -- (the library, its parameter) of either side. The chains propose
    /// such a pair's libraries to move together (the joint move): without it, a chain is a prisoner
    /// of the values of the tied parameters its start has, for a proposal to one library alone is
    /// refused by the equality.
    struct TiedPair { size_t lib_a = 0, par_a = 0, lib_b = 0, par_b = 0; };
    std::vector<TiedPair> tied_parameter_pairs() const;

private:
    struct Impl;  // the state and the compiled expressions
    std::unique_ptr<Impl> impl_;
};

/// The pairs of constraints that assign the same thing -- the index of a library, or its norm --, as their numbers in the set, the
/// earlier of the two first. The assignments are applied in order, so of two the last is what holds: with "LIB3_INDEX = LIB4_INDEX"
/// and "LIB3_INDEX EQ 22" LIB3 is fixed and the tie is lost. v05 goes on; `run` refuses.
std::vector<std::pair<size_t, size_t>> assigned_twice(const ConstraintSet& constraints);

/// Put a template combination into the state: the indices, then the index
/// assignments, then the parameters (those of the templates given). False
/// when the combination contradicts an index assignment: a library with an
/// index assignment has to have the template the assignment gives, cut
/// towards zero as v05 does. No condition is looked at here.
bool load_state(ConstraintSet& constraints, const std::vector<Library>& libraries, const std::vector<long>& indices);

/// load_state, and then whether every condition holds -- with the norms of
/// the state as they are (0 as a rule, a condition on a norm is not much to
/// look at before a fit).
bool set_state(ConstraintSet& constraints, const std::vector<Library>& libraries, const std::vector<long>& indices);

/// What adopt() came to.
enum class Adopted {
    Adopted,  // the combination is in the pool
    Failed,   // a condition that v05 applies here does not hold
    Outside,  // an index assignment gives a template outside its library
};

/// v05 when it builds its pool of template combinations: the index
/// assignments overwrite the indices of the libraries they assign -- `indices`
/// of those libraries is whatever it was, and is replaced by the assigned
/// index, truncated towards zero as v05 does; the other libraries must have
/// their index in `indices`. The parameters of the templates are loaded. An
/// assigned index outside its library is Outside: v05 would read past its
/// templates.
Adopted adopt(ConstraintSet& constraints, const std::vector<Library>& libraries, std::vector<long>& indices);

/// adopt(), with Outside an error.
bool adopt_state(ConstraintSet& constraints, const std::vector<Library>& libraries, std::vector<long>& indices);

// ---------------------------------------------------------------------------
// The search of michi2 v05
// ---------------------------------------------------------------------------
/// The search of michi2 v05, as it is: all the template combinations that
/// pass the constraints make a pool; every trial takes one of them and never
/// puts it back. Which one: for every parameter of every library a random
/// value is drawn around the smallest chi2 seen for that parameter so far,
/// with a width of the whole range of values (nothing seen yet: anywhere);
/// the values make a template per library, hence a combination, and that is
/// replaced by the combination in the pool nearest to it. Reproduced with
/// its quirks, since that is what a legacy run is for (see the tests).
///
/// Several of them can share a pool: every one is a walker of its own, with
/// its own draws and its own memory of the smallest chi2, and no combination
/// is taken twice. Take from them on one thread, in a fixed order, and what
/// they take does not depend on how many threads fit the trials.
class LegacySearch {
public:
    /// `constraints` may be null; its state is used while the pool is built.
    LegacySearch(const std::vector<Library>& libraries, ConstraintSet* constraints, Random& random);
    /// Another walker on the pool of `first`: the search of v05 on what is
    /// left of it. With the same draws as `first` it takes what `first` takes.
    LegacySearch(const LegacySearch& first, Random& random);
    ~LegacySearch();
    LegacySearch(const LegacySearch&) = delete;
    LegacySearch& operator=(const LegacySearch&) = delete;

    /// The combinations there were at the start (v05: NumbOfAllLoops).
    size_t size() const;
    /// The combinations not taken yet, by any walker on the pool.
    size_t left() const;
    /// v05: how many trials `-sampling` asks for less the one it always adds
    /// (a sampling below 1 is a fraction of the pool).
    static long loops(double sampling, size_t pool);
    /// Take the next combination, with its pool id. False when `trials`
    /// combinations were taken already by this one or the pool is empty.
    bool next(long trials, long long& id, std::vector<long>& indices);
    /// The chi2 of the combination taken last: the search draws around the
    /// smallest ones.
    void record(double chi2);

private:
    struct Impl;    // the pool
    struct Memory;  // what this walker has seen
    std::shared_ptr<Impl> impl_;
    std::unique_ptr<Memory> memory_;
    Random* random_;
};

}  // namespace michi2
