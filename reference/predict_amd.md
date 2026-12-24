# Propose a modal resolution from an AMD analysis

Optional model-assisted interpretation of an AMD trajectory using an
external bundle loaded by
[`load_amd_predictor()`](https://mmendoza1967.github.io/AMDconfigurations/reference/load_amd_predictor.md).
Supports both:

- **`AMD Reader v4.3.0`** (`amd_predictor_bundle_v430`): pure-R
  linear-memory \\\Theta(N D c)\\ per-pass streaming coreset and
  uniform-window extractor with closed-form spectral-adaptive fuzzifier
  \\m^\star(D\_{\mathrm{bulk}}, n\_{\mathrm{win}})\\, winsorized
  centered Haar–Stiefel Gaussian null reference, size-variable FCMA
  minority channel, 2D minimax saddle bridges, a five-family ensemble
  (`McFadden`, `HGB`, `ExtraTrees`, `RandomForest`, `MLP`), OOD novelty
  tempering, two separate logistic correctness calibrators
  (`one/several` and `exact-K`), and split-conformal five-band (\\K \in
  \\1\\\\, \\\\2,3\\\\, \\\\4..6\\\\, \\\\7..9\\\\, \\\\10..16\\\\)
  **Mondrian Ordinal Hulls** \\I_M^{0.90}(X)\\
  (`primary_conformal_interval_90`) and \\I_M^{0.95}(X)\\
  (`primary_conformal_interval_95`) over \\K \in \\1,\dots,16\\\\, where
  nonconformity quantiles are calibrated per **true oracle modal-count
  band** on the `cal_B` feature bank and applied to each candidate `k`
  via its own band threshold followed by contiguous integer hulling.
  Per-column reference-row shifted centering
  (`(X[, j] - X[1, j]) - mean(X[, j] - X[1, j])`) with
  overflow-protected difference extraction, per-column
  variation-anchored power-of-two exponent factorization (ignoring
  zero-variation constant columns and raising an explicit error on
  identically constant matrices), and norm-guarded
  (`||v_piv|| >= 0.5 * max_j ||v_j||`) reorthogonalized Gram–Schmidt
  projection make reversible binary unit changes
  (`identical(Y * 2^(-k), X)`) and entrywise exactly representable
  translations (`identical((X + 1 %*% t(b)) - 1 %*% t(b), X)`) exact
  whenever intermediate reference differences and column means do not
  underflow into IEEE-754 subnormals (with any subnormal intermediate
  mean rounding across the `2^(-900)` fast/factored threshold bounded
  below `1e-52` in canonical coordinates). Across the 19-population
  blind similarity benchmark (`X -> alpha * X %*% Q + 1 %*% t(b)`,
  `alpha > 0`, `Q in O(D)`), observed maximum absolute discrepancies
  were `2.04e-15` for canonical coordinates, `4.44e-16` for `m_star`,
  and `8.53e-14` for `d_bulk` (attained on
  `adv_s3_extreme_N_39000000_04`). For general floating-point inputs,
  canonical-coordinate differences scale with IEEE-754 representation
  error (`O((1 + ||b|| / (alpha * rms)) * eps)` for non-constant finite
  normal matrices) conditional on floating-point rounding preserving
  both the numerical rank and the selected pivot row sequence (i.e.,
  residual row norms bounded away from the `0.5` pivot threshold beyond
  rounding perturbations), while iterative Bezdek / FCMA trajectories
  and ensemble posteriors remain subject to finite-precision
  stopping-threshold and tie-breaking sensitivity at symmetric or
  over-partitioned saddles.

- **`drop-37` v3 reader** (`amd_predictor_bundle_v3_drop37`): fixed \\m
  = 2\\, \\c = 2,\dots,14\\ curve + 194 raw / 231 processed descriptors
  evaluated by five `ranger` forests (`0.4.0` contract).

## Usage

``` r
predict_amd(
  data,
  predictor,
  curve = NULL,
  seed = 1L,
  allow_extrapolation = FALSE,
  verbose = TRUE,
  max_working_bytes = 512 * 1024^2
)
```

## Arguments

- data:

  Numeric matrix or data frame, with observations in rows.

- predictor:

  An object returned by
  [`load_amd_predictor()`](https://mmendoza1967.github.io/AMDconfigurations/reference/load_amd_predictor.md).

- curve:

  Optional compatible `amd_curve` (`drop-37` workflow only; must remain
  `NULL` for `v4.3.0`, which extracts its own adaptive-`m*` streaming
  trajectory directly from `data`).

- seed:

  Positive integer controlling initializations and any deterministic
  window/coreset sampling. The caller's random-number state is
  preserved.

- allow_extrapolation:

  Logical (`drop-37` workflow only); expose off-grid
  simulation-reference values in `reference_reliability` without
  claiming distributional validity.

- verbose:

  Logical; report progress while computing a trajectory.

- max_working_bytes:

  Positive finite working-memory guard for the `drop-37` exact
  descriptors (default `512 MiB`; unused by the streaming `v4.3.0`
  extractor).

## Value

An object of class `"amd_prediction"`. For `v4.3.0` bundles, includes
`proposed_k`, `primary_conformal_interval_90` (90% Mondrian Ordinal
Hull), `primary_conformal_interval_95`, `conformal_set_90`
(APS-Mondrian), `posterior`, `m_star`, `d_bulk`, `one_vs_several_call`,
`reference_reliability`, `reliability`, `agreement`, `applicability`,
`curve`, and `diagnostics`.

## Details

In both generations, the target is the population density-mode count of
the synthetic oracle reference, distinct from generating mixture
components and from empirical configurations of the fitted FCM
partition. For `v4.3.0`, finite-sample per-true-band split-conformal
coverage (`>= 1 - alpha`) holds under within-band exchangeability of the
true-label nonconformity scores with the `cal_B` reference calibration
scores; end-to-end raw-matrix evaluation in R uses R's native
`Mersenne-Twister` stream and norm-guarded canonical frame rather than
Python's `PCG64` calibration stream, so its raw-matrix coverage is
backed by empirical prospective validation on blind synthetic cohorts
rather than an analytical cross-PRNG guarantee. Reliability and coverage
for arbitrary real-world distributions remain unestablished, and neither
the numerical AMD peak nor a certainty threshold acts as an automatic
`K` decision rule. The split-conformal guarantee of the Mondrian Ordinal
Hulls refers to exchangeability *within each true-count band* between
the analysed data's nonconformity score and the scores of the synthetic
`cal_B` calibration bank; it is not a guarantee for observational data
with dependent rows (repeated measures, families, batches) or from
distributions unlike the simulation families. When assigning
observations to empirical configurations, pass a
[`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
object and an explicitly justified `c` to
[`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md).
