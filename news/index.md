# Changelog

## AMDconfigurations 0.6.0

### Changed default

- **Breaking change in default output when the bulk dimension exceeds
  4:**
  [`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
  and the standalone mode of
  [`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md)
  now use `m = "adaptive"` by default (spectral-adaptive fuzzifier of
  Design Rule 1). If the estimated bulk dimension `D_bulk` is at most 4
  the result is exactly `m = 2`, as before. A larger `D_bulk` is
  necessary but not sufficient for `m` to fall below 2: the
  finite-sample noise edge can still keep `m = 2`. The adaptive value is
  a design rule against prototype collapse, not a universal guarantee.
  Pass a number such as `m = 2` to reproduce analyses made with earlier
  versions. The function signatures are unchanged. `m = "adaptive"`
  needs at least 5 complete rows and now fails with an explicit message
  otherwise.
  [`?compute_amd_curve`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
  explains in plain language what `m` controls and why it should fall
  below 2 in high-dimensional data. Frozen-reader workflows
  ([`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
  with `drop-37` bundles) still use the contract value `m = 2`.

### Informative variables (`identify_vi_amd()`)

- New optional `block_id`: `D`, `V` and `E` are built from whole blocks
  (families, individuals with repeated measures, batches); contrasts in
  `V` and `E` average within blocks and use blocks - 1 degrees of
  freedom; per-row and per-block scores are stored in the audit.
- New `$X_selected_linear` (counts divided by the confirmed exposure)
  ready for `compute_amd_curve(..., scale_data = FALSE)`.
- An explicit `exposure` that is not exactly constant is always
  honoured. Its anchor mean is computed strictly on `D` (or `D` + `V`
  for the sealed refit) without including rows of `E`, and exposure
  units do not matter. Global representability checks require finite
  `counts / exposure` rates and offsets within 300 natural-log units
  across all rows (so an extreme `E` exposure beyond 300 natural-log
  units from the `D` + `V` anchor safely triggers fallback to
  `D`-anchored offsets). `$X_selected_linear` is the selected counts
  divided by the user’s exposure.
- New `discovery_scale = "linear"` (search in linear scale, with
  deflation of unimodal megafactors) and `verify_linear_amd = TRUE`
  (held-out check of Euclidean AMD on `E`). With the defaults
  (`block_id = NULL`, `discovery_scale = "stabilized"`,
  `verify_linear_amd = FALSE`, `exposure = NULL`) the stabilised
  `VI-UNIFIED-2.1.0` search and envelope pipeline is preserved, with one
  correction inherited from 0.5.0: during the internal support pruning
  on `D`, every null alternative is now compared with the mixture on the
  same held-out rows (previously a null scored on a single fold could
  compete with the mixture scored on both). Results can therefore differ
  from 0.5.0 in rare cases. With `block_id`, the internal pruning folds
  are always whole blocks (balanced by size); if two such folds of at
  least four rows cannot be formed the unpruned block is kept. An
  explicit `exposure` must yield finite count/exposure rates and lie
  within 300 natural-log units of the `D` anchor mean (falling back to
  the `D`-anchored offsets if the `D` + `V` refit anchor exceeds 300
  natural-log units).
- Documentation of the offset anchoring (`D` for discovery and
  validation, `D` + `V` for the sealed refit before `E`).

### New utilities

- [`project_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/project_configurations.md)
  projects new observations onto frozen prototypes and frozen `m` with
  exact handling of zero distances, without recentring, and reports the
  distance to the nearest prototype with an out-of-coverage alarm.
  Variables are matched by name (an ambiguous reference is an error) and
  numerical compatibility of `ref_data` against the stored fit objective
  and memberships is checked.
- [`compare_configuration_replication()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compare_configuration_replication.md)
  compares the frozen projection with an independent refit (Hungarian
  matching of prototypes in original coordinates, full-denominator ARI
  and worst Jaccard, prototype and class-mean shifts, and `m*` /
  `D_bulk` of both fits).
- [`test_paired_persistence_centered()`](https://mmendoza1967.github.io/AMDconfigurations/reference/test_paired_persistence_centered.md)
  centred paired persistence with exact within-block permutations,
  invariant to the displacement common to a block.
- [`compute_adaptive_fuzzifier()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_adaptive_fuzzifier.md)
  gains `block_id` / `n_effective` to report how `m*` would change if
  the number of independent units replaced the number of rows.
- [`diagnose_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/diagnose_amd.md)
  and
  [`assign_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/assign_configurations.md)
  report prototype-separation guards (`min_center_distance`,
  `median_center_distance`, `min_to_median_center_ratio`,
  `near_duplicate_centers`).
- [`plot_amd_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_amd_configurations.md)
  and `plot_AMD(type = "configurations")` draw, always together, the AMD
  curve, the prototype plane and the disc of directions.

### Reproducibility and documentation

- [`compute_adaptive_fuzzifier()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_adaptive_fuzzifier.md),
  [`compute_canonical_m2_curve_streaming()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_canonical_m2_curve_streaming.md),
  [`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
  (v4.3.0),
  [`identify_vi_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/identify_vi_amd.md)
  and
  [`test_paired_persistence_centered()`](https://mmendoza1967.github.io/AMDconfigurations/reference/test_paired_persistence_centered.md)
  restore the caller’s `.Random.seed` (or its absence) on exit.
- [`?load_amd_predictor`](https://mmendoza1967.github.io/AMDconfigurations/reference/load_amd_predictor.md)
  documents how to obtain the external bundle and its official SHA-256;
  [`?predict_amd`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
  states the within-band exchangeability assumption of the conformal
  guarantee.

## AMDconfigurations 0.5.0

CRAN release: 2026-12-15

### Spectral-adaptive fuzzifier, streaming curves, and pure-R AMD Reader v4.3.0

- Added
  [`compute_adaptive_fuzzifier()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_adaptive_fuzzifier.md)
  implementing Design Rule 1 of `AMD Reader v4.3.0`: Satterthwaite
  isolation-guarded radial winsorization, Gavish-Donoho / BBP iterative
  spike deflation, fourth-order 4-index U-statistic bulk participation
  dimension `D_bulk`, smooth sphericity blending, and the closed-form
  BBP / Tracy-Widom fuzzifier `m*(D_bulk, n_win)` in `(1, 2]`.
- [`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
  retains `m = 2` and its exact 12-argument signature by default, and
  now also accepts `m = "adaptive"`, recording `m_mode = "adaptive"` and
  `adaptive_spectrum` in `settings`.
- Added
  [`compute_canonical_m2_curve_streaming()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_canonical_m2_curve_streaming.md)
  for linear-memory `Theta(N D c)` per-pass Bachem-Lucic-Krause coreset
  and chunked Bezdek streaming refinement at fixed `m = 2` without
  `O(N^2)` pairwise distance matrices.
- Extended
  [`load_amd_predictor()`](https://mmendoza1967.github.io/AMDconfigurations/reference/load_amd_predictor.md)
  and
  [`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
  to support external `amd_predictor_bundle_v430.rds` bundles in 100%
  pure base R (zero Python, `reticulate`, or `ranger` dependency;
  `digest` verifies the trusted SHA-256), delivering the five-family
  ensemble (`McFadden`, `HGB`, `ExtraTrees`, `RandomForest`, `MLP`), OOD
  novelty tempering, two separate logistic correctness calibrators
  (`one/several` and `exact-K`), APS-Mondrian sets, and contiguous
  five-band (`K in {1}`, `{2,3}`, `{4..6}`, `{7..9}`, `{10..16}`)
  true-`K` band-conditional **Mondrian Ordinal Hulls** `I_M^0.90(X)`
  (`primary_conformal_interval_90`) and `I_M^0.95(X)`
  (`primary_conformal_interval_95`) over `K in 1:16`. Finite-sample
  per-true-band split-conformal coverage (`>= 1 - alpha`) holds under
  within-band exchangeability of the true-label nonconformity scores
  with the synthetic `cal_B` calibration scores; raw-matrix evaluation
  in R uses R’s `Mersenne-Twister` stream and norm-guarded canonical
  frame and is supported by empirical prospective blind validation,
  while coverage for arbitrary real-world distributions remains
  unestablished.
- Full backward compatibility with `0.4.0`
  `amd_predictor_bundle_v3_drop37.rds` bundles, historical `0.1.0` curve
  objects, and all existing `0.4.0` contracts and terminology safeguards
  (`reliability` remains `NA` for arbitrary real distributions;
  empirical FCM configurations remain distinct from generator components
  and population density modes).

### Non-circular informative-variable identifier and verifier (VI-UNIFIED-2.1.0)

- Added
  [`identify_vi_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/identify_vi_amd.md)
  (with `print` and `summary` S3 methods) in 100% base R for strictly
  non-circular three-split (`D -> V -> E`) identification and held-out
  confirmation of variable subsets departing from a six-model unimodal
  null envelope across both discrete/compositional count matrices
  (`D`-only lattice detection, strict `S`-excluded complement exposure
  offsets `o_i`, NB log-linear factors and 1D/2D curved NB manifolds)
  and continuous matrices (Woodbury Student-`t` factors, Sinh-Arcsinh
  skew-`t` warps, and 1D curved Student-`t` manifolds), returning
  `$X_selected_amd` ready for downstream
  [`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
  or
  [`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md).

## AMDconfigurations 0.4.0

CRAN release: 2026-10-21

- Separated modal-count proposals, forest agreement, conditional
  simulation reference values and applicability to the analysed
  distribution.
- `reliability` no longer reports simulation calibration as established
  reliability for a new distribution. Continuous own-calibrator values
  are in `reference_reliability`; existing feature, output and numeric
  guards remain.
- Added `proposed_multiple_modes`; `has_structure` remains a
  compatibility alias.
- Adopted empirical configurations / clusters of the fitted FCM
  partition at a specified resolution, distinct from components, modes
  and modal basins.
- Included subsequent prospective and distribution-challenge evidence,
  including exact-count overconfidence and confident unanimous errors.
- Closed the augmented-training and modal-weight-control review. Both
  tested replacements are excluded from this release because substantial
  local regressions remain. The frozen drop-37 forests and own
  calibrators are retained.
- Added retrospective historical-benchmark and modal-basin assignment
  results for the frozen reader, with their distinct training and
  evaluation scopes.

## AMDconfigurations 0.3.0 (local release candidate)

- Adopted the full-six-family drop-37 reader. Its external v3 bundle
  excludes 37 dimensional descriptors, retaining 194 raw and 231
  processed predictors, and removes the tested common-unit sensitivity.
- Added own exact-K and one/several correctness calibrators fitted on
  selection only. Their assessment on the previously examined
  independently sampled bank is retrospective; the unchanged forests
  retain their prospective validation.
- Reliability remains continuous per prediction, without an automatic
  cutoff. Numerical-grid, output, missingness and constant safeguards
  remain in force; grid membership does not certify real-data geometry.
- Require the versioned v3 drop-37 bundle and checksum. Historical v1/v2
  bundles remain reproducible with matching historical releases.
  Excluded-family readers are archived diagnostics and are not deployed.
- Preserved the AMD definition, curve construction, assignments,
  feature-helper arithmetic, public historical snapshots and study
  classifications.

## AMDconfigurations 0.2.1

CRAN release: 2026-10-12

- Corrected the README model-manifest link for CRAN resubmission. The
  manifest remains available at the fixed v0.2.0 URL even though the
  external model directory is deliberately excluded from the CRAN source
  package.
- Updated package-version and installation references. The R
  implementation, bundled datasets, corrected-v2 forests and confidence
  calibrators are unchanged.
- Kept the original Ecography DOI as a plain identifier in the README;
  its publisher redirect returned HTTP 403 to automated URL checking.
  The cited article and DOI have not changed.

## AMDconfigurations 0.2.0

### Optional model-assisted interpretation and applicability

- The optional reader explicitly labels its target as the numerically
  resolved density-mode count used as the simulation reference, not the
  generating component count or a direct density measurement by AMD.

- Off-grid proposals themselves are labelled exploratory. Departures
  from omitted training-constant values suppress certainty, even when
  off-grid numerical values were explicitly requested. Predictions and
  models are unchanged.

- Resource diagnostics now distinguish exact partition distances from
  the frozen global-distance sample capped at 2000 rows. The prior
  blanket claim of exact distances was incorrect outside the assessed N
  grid.

- Bundle target, creation metadata and confidence-calibrator formulas
  are validated; unreachable legacy-loading branches were removed.

- Historical models, calibrators, feature-helper arithmetic, the AMD
  core and stored-partition diagnostics are unchanged. The same
  corrected-v2 bundle assembled for 0.2.0.9014 remains compatible.

- Added optional `load_amd_predictor(path, sha256)` and
  [`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md)
  with external corrected-v2 forests. No model download or training
  occurs.

- Historical v1 bundles are rejected by the corrected extractor, not
  silently reinterpreted. Their frozen study artefacts remain unchanged
  outside this API.

- The corrected reader uses zero for a nonexistent left-pair margin. Its
  historical confidence calibrators were reassessed, without refitting,
  on the previously examined final bank; this is retrospective transfer
  evidence.

- Structure-decision reliability and exact-K reliability are reported
  separately. Numerical-grid membership does not certify the geometry of
  real data. Certainties are suppressed by default outside the assessed
  N/D grid, and for unsupported outputs or previously unseen
  descriptor-missingness patterns.

- Diagnostics have an explicit working-memory guard before fitting.
  Exact partition distances and the frozen global-distance sample are
  distinguished explicitly.

- The base curve, assignment and descriptive workflow still need no
  forests, ranger or digest. The published AMD definition is unchanged.

### Stored-partition diagnostics

- Added
  [`diagnose_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/diagnose_amd.md)
  for descriptive, read-only summaries of a saved curve, its
  memberships, hard/soft group sizes and adjacent partition transitions.
- The returned dictionary defines every diagnostic and its scale.
  Missing neighbours and summaries of empty hard groups remain `NA`, not
  imputed.
- ARI and NMI are invariant to group labels, including single occupied
  groups. Directional overlaps distinguish fragmentation from source
  mixing.
- No new fits, resampling, sample distance matrices, automatic K
  decisions or calibrated certainties are produced. The original data
  are not required.
- The published AMD formula, primary fit selection and assignment are
  unchanged. The optional supervised reader is a separate operation with
  external models.

### AMD definition and curve construction

- AMD retains the published definition
  `mean(apply(membership, 1, max)) - 1 / c`. It is not normalised to
  `[0,1]`.
- [`amd_score()`](https://mmendoza1967.github.io/AMDconfigurations/reference/amd_score.md)
  is now an exported operation independent of the algorithm used to
  estimate memberships. It accepts the analytical `c = 1` case, whose
  AMD is zero.
- Operational AMD curves still begin at `c = 2`.
- At each candidate `c`, the primary curve point now comes from the
  converged fuzzy c-means fit with the smallest objective. Random starts
  are fitting attempts, not statistical replicates.
- Every selected fit is stored. The final assignment no longer comes
  from an additional unrecorded fuzzy c-means run.
- `c_peak` is the numerical maximum of the primary curve. The historical
  `c_opt` name remains as an alias but no longer represents an automatic
  scientific choice.

### Assignment and reproducibility

- The recommended workflow is `assign_configurations(curve, c)`, with
  `c` explicitly chosen after inspecting the curve and relevant
  evidence. It extracts the exact fit that produced the selected curve
  point.
- Direct fitting with `assign_configurations(data, c, ...)` remains
  available as a provisional compatibility interface.
- Supplied seeds are now actually applied and recorded. Named seed
  matrices preserve common fits when a candidate range is extended.
- Objectives, iterations, convergence, selected starts, preprocessing,
  omitted rows and a process-level reproducibility manifest are
  retained.
- Fits that reach `iter_max` are retained as diagnostics but cannot
  supply the selected curve point or standalone assignment. Candidate
  ranges now fail early when their upper value is not smaller than the
  complete sample size.
- New `amd_curve` and `amd_assignment` objects carry
  `schema_version = 2L`.

### Compatibility with saved 0.1.0 objects

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) recognise saved
  public 0.1.0 `amd_curve` objects. They warn that the minimum-objective
  primary curve cannot be reconstructed and use only the stored
  historical summaries. A legacy `c_opt` marker is drawn only with
  `type = "max"`, the series from which version 0.1.0 obtained it, and
  not on the stored mean.
- New curve objects retain the public 0.1.0 components `c_opt`, `max`,
  `mean`, `raw` and `coordinates`.
- Direct assignment objects retain `c_opt`, `cluster`, `membership`,
  `centers` and `objective`.
- The S3 plot methods use the active graphics device by default. The
  legacy `compute_amd_curve(..., plot_curve = TRUE)` interface retains
  its public default of opening a device; `open_device` has no effect
  when plotting is disabled.

### Intentional incompatible changes

- `estimate_sigma_equivalent()` and all sigma-equivalent classes and
  methods have been removed from the canonical package.
- The numerical values of a curve can differ from version 0.1.0 because
  that release did not apply its advertised seeds, selected the largest
  AMD across starts and then produced `coordinates` with an additional
  unrecorded fit.
- The default graph now shows the primary minimum-objective curve rather
  than the mean across starts. `type = "mean"` and `type = "max"` remain
  available as diagnostics.

### External model distribution

- Corrected-v2 forests are distributed separately from the package. The
  base curve, diagnostics and assignment workflow requires no model
  download, `ranger` or `digest`. Model loading requires an explicit
  trusted SHA-256.
- Historical v1 forests, calibrators and the local audit records remain
  unchanged. Corrected-reader confidence transfer is retrospective
  evidence, not a new prospective assessment or a claim of universal
  reliability.
