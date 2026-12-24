# Identify and Non-Circularly Verify Modal-Informative Variables (VI-UNIFIED-2.1.0)

Performs strictly non-circular three-way sample-split discovery,
validation, and held-out confirmation (`D -> V -> E`) of variable
subsets departing from an explicit unimodal factor and curved-manifold
null envelope (see Details), in either the discrete/compositional count
regime (Negative-Binomial log-linear factor mixtures and 1D/2D curved
manifolds with complement cell-exposure offsets \\o_i\\) or the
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
  seed = 0L,
  block_id = NULL,
  discovery_scale = c("stabilized", "linear"),
  verify_linear_amd = FALSE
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

- block_id:

  Optional vector of length `nrow(data)` identifying blocks of
  non-independent rows (genetic family, individual with repeated
  measures, batch, plate). When supplied, `D`, `V` and `E` are built
  from whole blocks (no block contributes to two splits; at least 15
  blocks are required, with at least 6/4/4 blocks and 36/18/18 rows in
  `D`/`V`/`E`), `split_sizes` acts as target proportions, and the paired
  contrasts in `V` and `E` average the score differences within each
  block and use blocks - 1 degrees of freedom. Per-row and per-block
  scores of `E` are stored in
  `$audit$E_confirmations[[k]]$E_result$block_aggregation_E`. Supply
  `split_seed` if rows are ordered by block. `NULL` (default) keeps the
  row-level behaviour of earlier versions.

- discovery_scale:

  `"stabilized"` (default, as in `VI-UNIFIED-2.1.0`) searches candidate
  blocks in `D` on stabilised views (logarithm and column
  standardisation in the count regime; robust/rank views in the
  continuous regime). `"linear"` searches in the linear scale that
  Euclidean AMD will use, without logarithms or per-column
  standardisation, with an additional view in which leading unimodal
  axes (megafactors) are deflated. The generative verification on `V`
  and `E` is unchanged.

- verify_linear_amd:

  Logical, default `FALSE`. If `TRUE`, the selected block must in
  addition show AMD above its bulk Gaussian reference, in linear scale
  with the spectral-adaptive `m*`, on the held-out rows of `E` alone (a
  permissive diagnostic gate: maximum bulk-null AMD excess above zero).
  The result is stored in `E_linear_amd`.

## Value

An S3 object of class `"amd_vi_verification"` containing `status`,
`signal_supported`, `regime`, `variable_exposure`, `selected_indices`
(1-based), `selected_names`, `secondary_scale_separated_indices`,
`X_selected`, `X_selected_amd` (exposure-stabilized, when
`regime == "count"`, with the confirmed offsets: anchored on `D` + `V`
when the sealed refit supplies the confirmation, or on `D` if the
`D`-only fallback is used), `X_selected_linear` (counts divided by the
user's exposure, or by the confirmed complement exposure when none was
supplied; the raw selected columns in the continuous regime; `NULL`
without confirmation), `split_indices`, `numerically_resolved`,
`estimand_boundaries`, and `audit`.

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

**Exposure offsets (count regime).** During candidate discovery in `D`
and validation in `V`, complement-exposure offsets are anchored strictly
on `D`. Before the single confirmation on `E`, the sealed model is
refitted on the union `D` + `V` with offsets recomputed on `D` + `V`
(falling back to the `D`-anchored offsets if that refit is not usable).
A user-supplied `exposure` anchor mean is computed exclusively on `D`
(or on `D` + `V` for the refit) and never includes rows of `E`, whatever
the units; representability checks (`|offset| <= 300` natural-log units
and finite `counts / exposure` rates) verify all rows to be processed,
so an extreme `E` exposure exceeding 300 natural-log units from the
`D` + `V` anchor triggers fallback to the `D`-anchored offsets. Internal
pruning on `D` partitions whole blocks (balanced by block size) when
`block_id` is given and keeps the unpruned block rather than splitting a
block if two whole-block folds of at least four rows cannot be formed.
`$X_selected_amd` uses the offsets of the evaluation that confirmed the
block. `$X_selected_linear` equals the selected counts divided by the
user's `exposure` when one is supplied, and the counts divided by the
confirmed (geometric-mean normalised) complement exposure otherwise; it
is ready for
`compute_amd_curve(..., m = "adaptive", scale_data = FALSE)`.

**Null envelope.** Depending on the regime and on the number of
variables (at least four for the larger families), the search compares
the mixture with up to seven (count) or eight (continuous) unimodal
specifications: factor models of dimension 0 to 3, one-dimensional
curved manifolds with and without an arc prior, a two-dimensional curved
manifold (counts) and, for continuous data, skew-t factor warps.
Confirmation certifies departure from *those* specifications at the
stated numerical adequacy and under the assumptions of the paired
contrasts; it is not a certificate against every possible unimodal
model.

**Independent units.** Rows of the same individual, family or batch are
not independent. With `block_id`, blocks are the independent units: the
minimum is 15 blocks (6/4/4 in `D`/`V`/`E`), so a study with, say, six
repeatedly sampled trees has six independent units and cannot be
analysed with this function. The contrast with few blocks (four or five
in `V` or `E`) has very low power and relies on a t approximation for
block means. Internal steps that fit and score on `D` use whole blocks
for their two folds when `block_id` is given.

**Linear mode and linear check.** `discovery_scale = "linear"` keeps the
linear geometry in the search of candidate blocks and in the internal
pruning on `D` (no logarithm, no per-column standardisation; one global
scale), and the full unpruned block is always among the proposals
evaluated on `V`. The generative verification on `V` and `E` is the same
as in the default mode. `verify_linear_amd` is a permissive exploratory
screen (maximum AMD excess over a bulk Gaussian reference above zero),
not a calibrated test; if it cannot be evaluated numerically,
`numerically_resolved` becomes `FALSE`.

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
