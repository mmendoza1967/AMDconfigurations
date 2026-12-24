Update from CRAN 0.5.0 to 0.6.0 (9 days after 0.5.0)

This quick update is requested because 0.5.0 (published 15 December 2026) shipped
an `m = 2` default that can lead to prototype collapse as the effective bulk
dimension grows, and because the audit of the seeded entry points recommended that
every exported function that draws random numbers restores the caller's
`.Random.seed` (or its absence) explicitly. No function was removed and no existing
argument order changed (`plot_AMD()` and `plot.amd_curve()` receive the new
optional `data` and `c` arguments after `...`).

## Summary of changes

- `compute_amd_curve()` and the matrix mode of `assign_configurations()` now use
  `m = "adaptive"` by default. The result is identical to `m = 2` whenever the
  estimated bulk dimension is at most 4; a larger bulk dimension is necessary but
  not sufficient for `m` to fall below 2 (documented as a change of default output
  in `NEWS.md`); `m = 2` reproduces the previous behaviour.
- `identify_vi_amd()` gains optional `block_id`, `discovery_scale` and
  `verify_linear_amd` (defaults keep the stabilised VI-UNIFIED-2.1.0 pipeline),
  plus `$X_selected_linear`. Two corrections are included: an explicit `exposure`
  now anchors offsets on `D` (or `D` + `V`) only, never on `E`; and the internal
  support pruning compares every null alternative with the mixture on the same
  held-out rows.
- New functions: `project_configurations()`, `compare_configuration_replication()`,
  `test_paired_persistence_centered()`, `plot_amd_configurations()` (and
  `plot_AMD(type = "configurations")`); `compute_adaptive_fuzzifier()` gains
  `block_id` / `n_effective`; `diagnose_amd()` reports prototype-separation guards.
- Seeded exported functions restore the caller's random-number state.
- Documentation of the external predictor bundle (Zenodo DOI and SHA-256) and of
  the within-band exchangeability assumption of the conformal guarantee.

## R CMD check results

- Windows x64, R 4.5.3, `R CMD check --as-cran` with all suggested packages, the
  external v4.3.0 bundle and `NOT_CRAN=true`: **0 errors | 0 warnings | 2 or 3
  notes**. The notes are "days since last update" (justified above), the local
  skip of HTML math rendering because package `V8` is not installed, and, when
  the machine cannot reach a time server, "unable to verify current time" from the
  future-timestamps check (an environment limitation, not a package issue).
- `testthat`: 0 failures; one expected skip (the integration test of the optional
  external drop-37 bundle, not available during base checks).
- The external model bundle (about 22.7 MiB) is not part of the source package and
  is never downloaded; the tests that use it are skipped when it is absent.
- Reverse dependencies: none on CRAN.
