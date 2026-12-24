# Compare a frozen projection with an independent refit on new data

For the same observations `newdata`, compares (i) their projection onto
the frozen prototypes and frozen fuzzifier of `reference` with (ii) an
independent refit of the same number of configurations. Refit prototypes
are matched one-to-one to the reference prototypes in the original
coordinates (Hungarian assignment on squared Euclidean distances; no
Procrustes rotation). All agreement measures use the *full* set of
evaluable observations: rows projected to an unexpected prototype are
never excluded, and their frequency is reported when `expected_clusters`
is given.

## Usage

``` r
compare_configuration_replication(
  newdata,
  reference,
  c = NULL,
  expected_clusters = NULL,
  its = 30L,
  iter_max = 1000L,
  seeds = NULL,
  ref_data = NULL
)
```

## Arguments

- newdata:

  Numeric matrix or data frame with observations in rows.

- reference:

  An `amd_curve` (then `c` is required) or an `amd_assignment` produced
  by
  [`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md).

- c:

  Integer number of configurations to use (required for an `amd_curve`;
  optional check for an `amd_assignment`).

- expected_clusters:

  Optional integer vector of reference configurations expected to occur
  in `newdata`; used to report the fraction of rows projected elsewhere.

- its, iter_max:

  Random starts and iteration limit of the independent refit.

- seeds:

  Optional positive integer seeds (one per start). If `NULL`,
  deterministic seeds derived from 2026 are used, so the caller's random
  number stream is not advanced.

- ref_data:

  Optional reference observations (the data used to build `reference`,
  either all input rows or only the complete rows) used to calibrate the
  out-of-coverage threshold. Variables are matched by name when both the
  data and the reference have names (missing, empty or duplicated names
  are errors); rows must match the observations of the fit, with the
  original values and order (numerical compatibility with the stored fit
  objective and memberships is checked, which can detect incompatible
  dimensions and many row permutations, though callers remain
  responsible for supplying the exact original matrix and row order).

## Value

An object of class `"amd_replication_comparison"` with `ari`,
`per_cluster_jaccard`, `worst_jaccard`, `n_evaluated`,
`unexpected_projection_count`, `unexpected_projection_fraction`,
`mean_bhattacharyya`, `fcm_center_shifts`, `hard_class_mean_shifts_new`,
`hard_class_mean_shifts_vs_ref`, `hard_class_mean_shifts_refit_vs_ref`,
`fuzzifier_comparison`, `center_matching` and the underlying
`projection` and `refit`.

## Details

When the number of rows is below about 1200 and the bulk dimension
exceeds 4, the spectral-adaptive fuzzifier depends on the sample size,
so the refit may use a different `m*` than the reference. Both values
and both bulk dimensions are returned, together with shifts of the fuzzy
prototypes and of the hard-assignment class means, as descriptive
context. None of them separates real drift from the dependence of `m*`
on the sample size or from sampling variation.

Prototype matching minimises the total squared distance between
prototypes in the original coordinates; it does not maximise label
agreement. The shifts of prototypes and of hard-class means are
*descriptive* diagnostics: none of them separates population drift from
sampling variation or from the dependence of `m*` on the sample size.
`hard_class_mean_shifts_new` compares projection and refit on the same
new sample; `hard_class_mean_shifts_vs_ref` compares the projected
classes of the new sample with the classes of the reference observations
(`ref_data`), and `hard_class_mean_shifts_refit_vs_ref` the refit
classes with them.

## See also

[`project_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/project_configurations.md)

## Examples

``` r
set.seed(2)
mk <- function(n) rbind(matrix(rnorm(2 * n, -3), ncol = 2),
                        matrix(rnorm(2 * n, 3), ncol = 2))
X <- mk(40); Xnew <- mk(30)
curve <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6,
                           verbose = FALSE)
cmp <- compare_configuration_replication(Xnew, curve, c = 2, its = 5, ref_data = X)
cmp$ari
#> [1] 1
```
