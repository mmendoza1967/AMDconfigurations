Update from CRAN 0.4.0 to 0.5.0 (55 days after 0.4.0)

## Summary of additions

- Adds closed-form spectral-adaptive fuzzifier selection (`compute_adaptive_fuzzifier()`
  and `compute_amd_curve(..., m = "adaptive")`) based on fourth-order bulk
  participation dimension and BBP / Tracy-Widom scaling.
- Adds linear-memory per-pass streaming canonical `m = 2` AMD curve construction
  (`compute_canonical_m2_curve_streaming()`) avoiding `O(N^2)` distance matrices.
- Extends `load_amd_predictor()` and `predict_amd()` to evaluate external
  `amd_predictor_bundle_v430.rds` five-family trajectory bundles with
  split-conformal band-conditional Mondrian Ordinal Hulls in 100% pure native R
  (`NeedsCompilation: no`, zero Python or `ranger` requirement), while preserving
  full backward compatibility with `0.4.0` `drop-37` bundles and `0.1.0` curves.
- Adds `identify_vi_amd()` for strictly non-circular three-split (`D -> V -> E`)
  informative-variable identification and verification across discrete or
  compositional count matrices and continuous matrices in base R.

## R CMD check results

- Checked across Ubuntu Linux (R-devel, R-release, R 4.1), macOS (R-release), and
  Windows 10 x64 (R-release / R 4.5.3 with `--as-cran`, remote CRAN incoming
  feasibility, file-URI checks, rebuilt HTML vignette, and PDF manual; total test
  runtime ~29s): **0 errors | 0 warnings | 0 notes** on Ubuntu/CI (1 local Windows
  note when optional `V8` is not installed).
- Checked reverse dependencies in the CRAN source index: 0 reverse dependencies.
