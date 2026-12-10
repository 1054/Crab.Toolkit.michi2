// The normal distribution in one dimension and in several: the quantile, and
// the probability that correlated normal variables are all of one sign --
// what is needed to integrate the coefficients of a fit out.
#pragma once

#include <vector>

namespace michi2 {

/// The standard normal distribution below x.
double normal_below(double x);

/// The standard normal quantile: x with the normal distribution below it equal to `p`.
double normal_quantile(double p);

/// The probability that every one of some correlated normal variables is 0 or more.
struct Orthant {
    double probability = 1.0;
    unsigned in_doubt = 0;  // how many of them had a chance of being negative (or, of a box, of being outside)
    unsigned method = 0;    // 0: a closed form; 1: by a rule over the first of two; 2: by a Halton sequence over all but the last
};

/// The probability that normal variables with the standardised means `mean`
/// and the correlation `correlation` (row by row) are all 0 or more.
///
/// A variable with a chance below `doubt` of being negative is left out of the
/// count: the result is short of the truth by at most as much as their number
/// times `doubt`. Of the others (at most 31), one is had in a closed form, two
/// by a rule that is right to rounding, and more by a Halton sequence of
/// 16384 points and more, within about 1e-4 of the truth. The correlation has
/// to be positive definite: an error otherwise.
Orthant orthant_probability(const std::vector<double>& mean, const std::vector<double>& correlation, double doubt = 1e-9);

/// The same within a box: every variable 0 or more and below its upper limit
/// (`upper`, one per variable, in the units of the variable -- of its standard
/// deviation), for the chance that coefficients with a flat prior lie where
/// it says. Empty `upper`: none, and the result is that of orthant_probability.
Orthant box_probability(const std::vector<double>& mean, const std::vector<double>& correlation, const std::vector<double>& upper,
                        double doubt = 1e-9);

}  // namespace michi2
