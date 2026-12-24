# Project new observations onto frozen configurations

Assigns fuzzy memberships to observations that were *not* used to fit a
set of configurations, using the frozen prototypes and the frozen
fuzzifier `m` of the reference analysis. Nothing is refitted and the new
sample's own mean or scale are never used: the preprocessing stored in
the reference (retained variables, centring and scaling) is applied to
`newdata`.

## Usage

``` r
project_configurations(
  newdata,
  reference,
  c = NULL,
  ref_data = NULL,
  coverage_quantile = 0.99,
  coverage_mult = 1.5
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

- coverage_quantile:

  Quantile (default `0.99`) of the reference nearest-prototype
  distances.

- coverage_mult:

  Multiplier (default `1.5`) applied to that quantile.

## Value

An object of class `"amd_projection"` with `membership`, `cluster` (hard
assignment in the reference labelling), `max_membership`, `amd` (mean
winning membership minus 1/c), `nearest_center_dist`, `out_of_coverage`,
`coverage_threshold`, `coverage_basis`, `c`, `m`, `complete_rows` and
`omitted_rows`.

## Details

Memberships sum to one by construction, so they cannot reveal an
observation that lies far from every prototype. `nearest_center_dist`
(Euclidean distance to the closest frozen prototype, in the fitted
coordinates) and the `out_of_coverage` flag are therefore reported
separately. When `ref_data` (the reference observations) is supplied,
the coverage threshold is `coverage_mult` times the `coverage_quantile`
of the reference distances to their nearest prototype; otherwise a
documented heuristic based on the span of the prototypes is used.

## See also

[`compare_configuration_replication()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compare_configuration_replication.md),
[`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md)

## Examples

``` r
set.seed(1)
X <- rbind(matrix(rnorm(80, -3), ncol = 2), matrix(rnorm(80, 3), ncol = 2))
curve <- compute_amd_curve(X, its = 2, nin = 2, nsp = 3, seeds = 1:4,
                           verbose = FALSE)
Xnew <- rbind(matrix(rnorm(20, -3), ncol = 2), matrix(rnorm(20, 3), ncol = 2))
proj <- project_configurations(Xnew, curve, c = 2, ref_data = X)
table(proj$cluster)
#> 
#>  1  2 
#> 10 10 
```
