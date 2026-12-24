# Load an external AMD reader bundle (v4.3.0 or drop-37 v3)

Loads the external frozen model bundle used by
[`predict_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/predict_amd.md).
Both the pure-R spectral-adaptive streaming reader bundle
(`amd_predictor_bundle_v430`, five model families + split-conformal
Mondrian Ordinal Hull quantiles, requiring no external ML packages) and
the `0.4.0` drop-37 bundle (`amd_predictor_bundle_v3_drop37`, requiring
`ranger` at prediction time) are supported. Loading verifies a
caller-supplied SHA-256, validates the model and feature contracts, and
never downloads or refits a model. Historical v1/v2 bundles remain
reproducible with their matching historical package versions.

## Usage

``` r
load_amd_predictor(path, sha256)
```

## Arguments

- path:

  Path to an `amd_predictor_bundle_v430` or
  `amd_predictor_bundle_v3_drop37` RDS file.

- sha256:

  Expected 64-character SHA-256 from the matching bundle manifest. The
  optional package `digest` is required for this integrity check.

## Value

An object inheriting from class `"amd_predictor"` (and
`"amd_predictor_v430"` for `v4.3.0` bundles).

## Obtaining and verifying the bundle

The external `amd_predictor_bundle_v430.rds` file (about 22.7 MiB) is
not part of the package tarball and is never downloaded by the package.
Obtain it from the Zenodo record `doi:10.5281/zenodo.25162719` or from
the GitHub release of the matching package version, together with its
manifest. The official SHA-256 of the v4.3.0 bundle is
`3c2e205100cfc4788661747b8cd033f746f4ab595088376356fd4ec45e339dcf`. If
the file is missing the function stops with a local error and makes no
network call; if the checksum differs the bundle is not loaded.
