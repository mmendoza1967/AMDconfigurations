# Compute Spectral Bulk Participation Dimension and Adaptive Fuzzifier m\*

Evaluates Design Rule 1 of `AMD Reader v4.3.0`: Satterthwaite and
isolation-guarded radial winsorization, Gavish–Donoho / BBP iterative
spike deflation, fourth-order 4-index U-statistic / Chen–Zhang–Zhong
bulk participation dimension \\D\_{\mathrm{bulk}}\\, smooth sphericity
blending, and the closed-form BBP / Tracy–Widom adaptive fuzzifier
\\m^\star(D\_{\mathrm{bulk}}, n\_{\mathrm{win}}) \in (1, 2\]\\.

## Usage

``` r
compute_adaptive_fuzzifier(
  X,
  win_size = 1200L,
  seed = 2026L,
  cfg = NULL,
  block_id = NULL,
  n_effective = NULL
)
```

## Arguments

- X:

  Numeric matrix or data frame (`n` observations in rows, `d` variables
  in columns). If `n > win_size`, an unweighted uniform window of
  `win_size` rows is sampled deterministically using `seed`.

- win_size:

  Integer uniform window cap (default `1200L`).

- seed:

  Positive integer seed used only when `nrow(X) > win_size` (caller's
  RNG state is preserved).

- cfg:

  Optional list overriding `.amd_v43_default_extractor_config()`.

- block_id:

  Optional vector of length `nrow(X)` identifying correlated observation
  blocks (for example individuals with repeated measures, genetic
  families or batches). It never changes the primary result; when
  supplied, a `block_sensitivity` component reports how much `m_star`
  would change if the number of independent units, rather than the
  number of rows, were used in the finite-sample noise edge, and
  `m_star` / `d_bulk` recomputed on the matrix of block means (when
  there are at least five blocks).

- n_effective:

  Optional single number (at least 2) giving an assumed effective number
  of independent observations, used only for the `block_sensitivity`
  diagnostic. If `block_id` is supplied and `n_effective` is `NULL`, the
  number of unique blocks is used.

## Value

Named list containing `d_eff_total`, `d_bulk_raw_deflated`,
`sphericity_sb`, `sphericity_weight`, `d_bulk`, `n_spikes`, `gamma_win`,
`p_bbp`, `p_noise`, `p_star`, and `m_star`. When `block_id` or
`n_effective` is supplied, a further component `block_sensitivity` is
added.

## Details

The calculation treats every row as an independent observation when it
evaluates the random-noise edge of the spectrum. For stacked repeated
measures this understates finite-sample noise; `block_id` and
`n_effective` quantify the consequence without altering the default
behaviour.

## Examples

``` r
set.seed(42)
X <- matrix(rnorm(200 * 25), nrow = 200, ncol = 25)
spec <- compute_adaptive_fuzzifier(X)
spec$m_star
#> [1] 1.218977
```
