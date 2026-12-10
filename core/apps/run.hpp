// michi2-core run: a fit by a run specification, with the solvers of the core.
//
//   michi2-core run --spec FILE [--threads N] [--out DIR]
//
// The specification is JSON (michifmt "MICHI2-RUN", version 1). It says:
//   run          {name, output_dir, seed, threads}
//   observation  {file, redshift | stretch, filters}
//   components   [{name, library}, ...]
//   constraints  [expression, ...]              in the syntax of michi2 v05
//   coefficients {non_negative, mode}           profile: the coefficients of the lowest chi2
//   solver       {type, budget_seconds, evidence, enumerate, mcmc, nested}
//   outputs      {legacy_compat}
// and what was found is written into the directory of the run:
//   spec.json         the specification as the core had it
//   bestfit.json      the combination of the lowest chi2, and the model it makes
//   posterior.json    of every template, and of every value of every parameter: the posterior and the lowest chi2
//   samples.json      what samples.bin holds
//   samples.bin       the draws from the posterior
//   evidence.json     the evidence
//   diagnostics.json  what the solver did, and what it says of itself
//   legacy/fit.out    the table of michi2 v05, when asked for
#pragma once

#include <string>
#include <vector>

namespace michi2 {
namespace app {

int run_command(const std::vector<std::string>& args);

}  // namespace app
}  // namespace michi2
