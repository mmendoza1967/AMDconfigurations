# Compute Spectral Bulk Participation Dimension and Adaptive Fuzzifier m\*

Evaluates Design Rule 1 of `AMD Reader v4.3.0`: Satterthwaite and
isolation-guarded radial winsorization, Gavish–Donoho / BBP iterative
spike deflation, fourth-order 4-index U-statistic / Chen–Zhang–Zhong
bulk participation dimension \\D\_{\mathrm{bulk}}\\, smooth sphericity
blending, and the closed-form BBP / Tracy–Widom adaptive fuzzifier
\\m^\star(D\_{\mathrm{bulk}}, n\_{\mathrm{win}}) \in (1, 2\]\\.

## Usage

``` r
compute_adaptive_fuzzifier(X, win_size = 1200L, seed = 2026L, cfg = NULL)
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

## Value

Named list containing `d_eff_total`, `d_bulk_raw_deflated`,
`sphericity_sb`, `sphericity_weight`, `d_bulk`, `n_spikes`, `gamma_win`,
`p_bbp`, `p_noise`, `p_star`, and `m_star`.

## Examples

``` r
set.seed(42)
X <- matrix(rnorm(200 * 25), nrow = 200, ncol = 25)
spec <- compute_adaptive_fuzzifier(X)
spec$m_star
#> [1] 1.218977
```
