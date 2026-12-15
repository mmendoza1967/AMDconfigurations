# Optional external AMD reader bundles (v4.3.0 and drop-37 v3)

`AMDconfigurations 0.5.0` never embeds or automatically downloads large fitted
models. `load_amd_predictor(path, sha256)` and `predict_amd(data, predictor)`
support two SHA-256-verified external `.rds` bundles:

1. **`AMD Reader v4.3.0` (`amd_predictor_bundle_v430.rds`, `manifest_v430.json`)**:
   - Size: `23,835,548` bytes (`22.73 MiB`).
   - SHA-256: `3c2e205100cfc4788661747b8cd033f746f4ab595088376356fd4ec45e339dcf`.
   - Permanent data & model archive: `doi:10.5281/zenodo.25162719`.
   - Evaluated in 100% pure base R (`NeedsCompilation: no`; requires neither
     Python/`reticulate` nor `ranger`).
   - Combines the linear-memory `Theta(N D c)` per-pass streaming coreset and
     spectral-adaptive fuzzifier `m*(D_bulk, n_win)` trajectory extractor (54
     similarity-invariant descriptors + 10 curve-context descriptors = 64
     features across `c = 1..16`) with the frozen five-family ensemble
     (`McFadden`, `HGB`, `ExtraTrees`, `RandomForest`, `MLP`), OOD novelty
     tempering, separate calibrated `one/several` and `exact-K` certainties,
     APS-Mondrian sets, and contiguous band-conditional **Mondrian Ordinal
     Hulls** `I_M^0.90(X)` and `I_M^0.95(X)` calibrated on 955 held-out `cal_B`
     populations (`0 / 1,929` prospective blind mismatches vs. the reference
     Python production archive).

2. **`drop-37` v3 reader (`amd_predictor_bundle_v3_drop37.rds`, `manifest.json`)**:
   - Size: `51,787,778` bytes.
   - SHA-256: `3407a5a55c30a70e150afaa16a52ee4f2c8d3ed265941f3af8c4cb9d0c99035f`.
   - Retained with 100% backward compatibility from `0.4.0` (fixed `m = 2`,
     `c = 2..14`, five 1000-tree `ranger` forests over 194 raw / 231 processed
     predictors).

In both generations, empirical configurations of a fitted FCM partition remain
distinct from generator components, population density modes, and modal basins;
finite-sample split-conformal coverage and calibrated certainties rely on
exchangeability with the synthetic calibration bank and are not claimed as
certified reliability for arbitrary real-world distributions.

Models: CC BY 4.0, Manuel Mendoza. Package code: MIT.
