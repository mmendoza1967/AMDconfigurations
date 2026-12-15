# Compute Canonical Fixed m = 2 Streaming AMD Curve on Large Matrices

Computes the canonical `AMDconfigurations` trajectory \\\mathrm{AMD}(c)
= \overline{u}\_{\max} - 1/c\\ at fixed \\m = 2\\ in linear \\\Theta(N D
c)\\ per-pass streaming memory without allocating \\O(N^2)\\ pairwise
distance matrices (reproducing the 668,602-cell Marine Atlas curve to
\\\le 6.3 \times 10^{-4}\\ in seconds).

## Usage

``` r
compute_canonical_m2_curve_streaming(
  data,
  c_values = 2:9,
  coreset_size = 2400L,
  n_starts = 10L,
  max_iter = 180L,
  refine_iters = 6L,
  scale_data = FALSE,
  seed = 2026L
)
```

## Arguments

- data:

  Numeric matrix or data frame (`N` rows, `D` columns).

- c_values:

  Integer vector of candidate resolutions (`>= 2`).

- coreset_size:

  Integer Bachem–Lucic–Krause coreset size (`2400L`).

- n_starts:

  Integer number of `D^2` initializations per `c` (`10L`).

- max_iter:

  Integer max iterations on coreset (`180L`).

- refine_iters:

  Integer max full-data streaming Bezdek passes (`6L`).

- scale_data:

  Logical; standardize columns to zero mean and unit SD before global
  RMS scaling (`FALSE` by default).

- seed:

  Positive integer seed (caller's RNG state is preserved).

## Value

Named numeric vector of canonical \\m = 2\\ AMD values.

## Examples

``` r
set.seed(42)
X <- rbind(
  matrix(rnorm(80 * 3, mean = -3), ncol = 3),
  matrix(rnorm(80 * 3, mean = 3), ncol = 3)
)
compute_canonical_m2_curve_streaming(X, c_values = 2:4, n_starts = 2L, seed = 101L)
#>         2         3         4 
#> 0.4748336 0.4907144 0.4354754 
```
