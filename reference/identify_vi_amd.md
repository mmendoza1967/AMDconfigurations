# Identify and Non-Circularly Verify Modal-Informative Variables (VI-UNIFIED-2.1.0)

Performs strictly non-circular three-way sample-split discovery,
validation, and held-out confirmation (`D -> V -> E`) of variable
subsets departing from an explicit six-model unimodal factor and
curved-manifold null envelope, in either the discrete/compositional
count regime (Negative-Binomial log-linear factor mixtures and 1D/2D
curved manifolds with complement cell-exposure offsets \\o_i\\) or the
continuous regime (Woodbury Multivariate Student-\\t\\ factor mixtures,
Sinh–Arcsinh skew-\\t\\ warps, and 1D curved Student-\\t\\ manifolds).

## Usage

``` r
identify_vi_amd(
  data,
  case_id = "amd_vi_case",
  regime = c("auto", "count", "continuous"),
  exposure = NULL,
  split_sizes = NULL,
  split_seed = NULL,
  max_directions = 6L,
  seed = 0L
)
```

## Arguments

- data:

  Numeric matrix or data frame (`N >= 120` observations in rows,
  `P >= 8` variables in columns).

- case_id:

  Character label used for deterministic sub-model seeding.

- regime:

  Measurement regime: `"auto"` (default lattice/quanta detection),
  `"count"`, or `"continuous"`.

- exposure:

  Optional positive numeric vector of length `nrow(data)` giving known
  observation/cell totals \\L_i\\ in the count regime.

- split_sizes:

  Optional integer vector `c(n_D, n_V, n_E)` with each split `>= 40` and
  `sum(split_sizes) <= nrow(data)`. Defaults to a `60% / 20% / 20%`
  partition.

- split_seed:

  Optional integer seed. When `NULL` (default, matching the
  `VI-UNIFIED-2.1.0` benchmark protocol), contiguous row blocks `1:n_D`,
  `(n_D+1):(n_D+n_V)`, `(n_D+n_V+1):(n_D+n_V+n_E)` are used. Supply an
  integer (e.g. `split_seed = 2026L`) whenever input rows may be ordered
  by group, batch, or time (caller's RNG state is preserved).

- max_directions:

  Integer maximum candidate modal directions on `D` (default `6L`).

- seed:

  Optional integer offset added to deterministic sub-model seeds (`0L`
  by default).

## Value

An S3 object of class `"amd_vi_verification"` containing `status`,
`signal_supported`, `regime`, `variable_exposure`, `selected_indices`
(1-based), `selected_names`, `secondary_scale_separated_indices`,
`X_selected`, `X_selected_amd` (exposure-stabilized with `D`-anchored
offsets when `regime == "count"`), `split_indices`,
`numerically_resolved`, `estimand_boundaries`, and `audit`.

## Details

In accordance with the `AMDconfigurations` estimand taxonomy,
confirmation on `E` certifies departure of the selected variable block
from the tested unimodal envelope; it does not by itself claim a
specific population mode count \\K\_{\mathrm{mode}}\\ (pass
`$X_selected_amd` to
[`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
or
[`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
for trajectory and modal-count analysis), nor does it certify absence of
signal in unselected variables.

## Examples

``` r
set.seed(123)
X_null <- matrix(rnorm(120 * 8), nrow = 120, ncol = 8)
vi_null <- identify_vi_amd(X_null, max_directions = 1L)
vi_null$signal_supported
#> [1] FALSE

# \donttest{
X <- matrix(rnorm(135 * 10), nrow = 135, ncol = 10)
g <- sample.int(2L, 135, replace = TRUE)
X[, 1:5] <- X[, 1:5] + ifelse(g == 1L, -4.0, 4.0)
vi <- identify_vi_amd(X, max_directions = 1L)
vi$selected_indices
#> [1] 1 2 3 4 5
# }
```
