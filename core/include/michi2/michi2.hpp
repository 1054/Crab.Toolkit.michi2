// MiChi2 core: reading libraries and observations, mapping observation points
// onto library channels, and solving for the normalisation coefficients.
//
// The conventions of michi2 v05 are kept where they define the numbers:
// the ASCII library format, and the rule that gives a template's value at an
// observation point.

#pragma once

#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace michi2 {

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

    std::vector<std::string> par_name;  // TPARn
    std::vector<std::string> par_unit;  // from the unit line of the header, when there is one
    std::vector<long> npar_values;      // NPARn: how many values parameter n has
    /// The values of every parameter. The first parameter varies fastest: the
    /// parameter values of template t are par_values[k][subindex(t, k)].
    std::vector<std::vector<double>> par_values;

    std::vector<std::string> column_name;  // the last two lines of the header
    std::vector<std::string> column_unit;
    std::map<std::string, std::string> header;  // every "KEY = value" of the header
    double xmin = 0.0;
    double xmax = 0.0;

    const double* row(long t) const { return values.data() + t * nchan; }
    const double* par(long t) const { return params.data() + t * npar; }
    /// How far apart two templates are that hold consecutive values of parameter k:
    /// the product of the numbers of values of the parameters that vary faster.
    long stride(int k) const;
    /// Which of the values of parameter k the template t holds.
    long subindex(long t, int k) const { return (t / stride(k)) % npar_values[k]; }
};

/// Read an ASCII library in the format of michi2 v05.
Library read_library(const std::string& path);
Library read_library(std::istream& stream, const std::string& name);

/// Observed values: `x` in the frame of the observation file, `y` and `yerr`.
struct Observation {
    std::vector<double> x, y, yerr;
};

/// Read an observation file: three columns (x, y, error) with '#' comments.
Observation read_observation(const std::string& path);
Observation read_observation(std::istream& stream, const std::string& name);

/// A response curve: `x` in the frame of the observation file, transmission `y`.
struct FilterCurve {
    std::vector<double> x, y;
};

FilterCurve read_filter_curve(const std::string& path);
FilterCurve read_filter_curve(std::istream& stream, const std::string& name);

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

}  // namespace michi2
