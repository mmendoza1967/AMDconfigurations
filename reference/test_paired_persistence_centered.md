# Centred paired persistence between two visits

Quantifies whether individuals keep their position relative to their
group between two visits, after removing the displacement shared by the
whole group. Within each block (for example family x treatment, or a
month x cohort cell), each visit is centred on its own block mean, which
removes the common shift
`||mean_block(visit 1) - mean_block(visit 2)||^2` exactly. The index
`P = 1 - sum ||x1 - x2||^2 / (sum ||x1||^2 + sum ||x2||^2)` (computed on
the centred values) equals 0 on average when individuals are
exchangeable within their block and is positive when individuals keep
their relative position. The p-value is obtained by permuting
individuals within blocks (one-sided). Under the null the second visit
may be re-paired at random *within each block* (conditional
exchangeability of the pairing inside blocks); the null expectation of
the index is exactly zero, while the p-value is a Monte Carlo estimate
`(1 + #{permuted >= observed}) / (B + 1)` with `B = n_perm`. The index
pools blocks in proportion to their dispersion, so blocks with larger
within-block spread weigh more. Repeated visits of the same individual,
branch or tree do not add independent units: the number of individuals
(or of blocks, for block-level conclusions) bounds the evidence.

## Usage

``` r
test_paired_persistence_centered(
  X_t1,
  X_t2,
  block_id = NULL,
  n_perm = 999L,
  seed = 2026L
)
```

## Arguments

- X_t1, X_t2:

  Numeric matrices with the same dimensions: the same individuals (rows,
  in the same order) at visits 1 and 2.

- block_id:

  Optional vector (length `nrow(X_t1)`) of blocks; `NULL` uses a single
  block.

- n_perm:

  Number of permutations (at least 19, default 999).

- seed:

  Positive integer seed; the caller's random-number stream is preserved.

## Value

An object of class `"amd_paired_persistence"` with
`persistence_index_centered`, `p_value`, `n_evaluated`,
`n_excluded_singleton_rows`, `n_permutable_blocks`,
`raw_mean_sq_displacement`, `centered_mean_sq_displacement`,
`common_block_shift_mean_sq`, `null_mean_sq_displacement` and
`null_quantiles`.

## Details

The function never changes the coordinates that are later given to AMD:
the centring is internal to this test. Blocks with a single observation
carry no within-block information and are excluded (reported).

## Examples

``` r
set.seed(3)
id <- matrix(rnorm(40 * 3), 40)
X1 <- id + matrix(rnorm(120, sd = 0.5), 40)
X2 <- id + 2 + matrix(rnorm(120, sd = 0.5), 40)   # common shift, same positions
test_paired_persistence_centered(X1, X2, n_perm = 99)
#> Centred paired persistence (within-block permutation test)
#>   Individuals evaluated: 40 in 1 block(s); excluded singletons: 0
#>   Centred persistence index: 0.701   one-sided p = 0.0100 (99 permutations)
#>   Mean squared displacement: raw 14.54, centred 1.682 (common block shift 12.85)
```
