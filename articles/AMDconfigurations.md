# The computational core of Average Membership Degree

## Scope

Average Membership Degree (AMD) is a summary of a soft-membership
matrix. It is not a clustering algorithm. The package currently uses
fuzzy c-means to estimate memberships when constructing an AMD curve,
but this backend is conceptually separate from the definition of the
index.

For a membership matrix $`U=(u_{ij})`$ with $`n`$ observations and $`c`$
columns,

``` math
\operatorname{AMD}(U)=\frac{1}{n}\sum_{i=1}^{n}\max_j(u_{ij})-\frac{1}{c}.
```

Therefore $`0 \leq \operatorname{AMD}(U) \leq 1-1/c`$. AMD is zero when
every row is uniform and reaches its upper bound for crisp memberships.
The formula also accepts $`c=1`$, where AMD is zero, but operational
curves compare alternative resolutions and begin at $`c=2`$.

## Constructing a curve

For each candidate $`c`$,
[`compute_amd_curve()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_amd_curve.md)
runs several initialisations of the current fuzzy c-means backend.
Random starts are computational attempts to estimate the same solution,
not statistical replicates. The converged fit with the smallest fuzzy
c-means objective supplies the primary curve point.

The following example contains three groups by construction.

``` r

set.seed(8301)
X <- rbind(
  matrix(rnorm(90, mean = 0, sd = 0.7), ncol = 3),
  matrix(rnorm(90, mean = 4, sd = 0.7), ncol = 3),
  matrix(rnorm(90, mean = 8, sd = 0.7), ncol = 3)
)

candidate_c <- 2:5
starts <- 3L
seed_matrix <- outer(
  seq_len(starts),
  candidate_c,
  function(start, c) 100000L + 1000L * c + start
)
colnames(seed_matrix) <- as.character(candidate_c)

amd_curve <- compute_amd_curve(
  X,
  its = starts,
  nin = min(candidate_c),
  nsp = max(candidate_c),
  seeds = seed_matrix,
  iter_max = 1000,
  verbose = FALSE
)

data.frame(
  c = candidate_c,
  AMD = unname(amd_curve$curve),
  converged_starts = colSums(amd_curve$converged)
)
#>   c       AMD converged_starts
#> 2 2 0.3466353                3
#> 3 3 0.6309742                3
#> 4 4 0.6310310                3
#> 5 5 0.5942833                3

abs(amd_curve$curve[["3"]] - amd_curve$curve[["4"]])
#> [1] 5.679318e-05
```

``` r

plot(amd_curve, open_device = FALSE)
```

![](AMDconfigurations_files/figure-html/curve-plot-1.png)

Named seed matrices make the mapping from `(start, c)` explicit. If a
wider candidate range uses the same master matrix, all common fits
remain identical.

New curve objects carry `schema_version = 2L`. Saved public 0.1.0
objects can still be printed, summarised and plotted from their stored
`mean` and `max` values. They emit a warning because they do not contain
objectives and fitted memberships from which the current primary curve
could be reconstructed.

This deliberately retained example also illustrates why the complete
curve is the primary object of interpretation. The data generator
contains three groups, yet the AMD values at `c=3` and `c=4` are nearly
tied and the numerical winner can be `c=4`. The subsequent decline
supports a well-defined resolution around that short plateau, but the
isolated arithmetic maximum does not by itself distinguish three
generating components from a four-part refinement. The illustrative
resolution `c=3` is specified explicitly below; neither generator
component count nor
[`which.max()`](https://rdrr.io/r/base/which.min.html) establishes a
density-mode count.

## Reading before assigning

`c_peak` and its compatibility alias `c_opt` report the first numerical
maximum of the evaluated primary curve. They do not encode a complete
scientific rule. In particular:

- a maximum at the right boundary has no observed post-peak behaviour;
- nearly equal adjacent values may represent a resolution plateau;
- exact ties are reported at the smaller `c`;
- an internal maximum should be considered with its subsequent decline,
  stability and the range examined.

The package therefore requires an explicit `c` when extracting
assignments. Here `c=3` illustrates a partition with the same number of
configurations as generator components. This does not independently
verify modal truth.

``` r

chosen_c <- 3L
assignment <- assign_configurations(amd_curve, c = chosen_c)

identical(
  assignment$membership,
  amd_curve$selected_fits[[as.character(chosen_c)]]$membership
)
#> [1] TRUE
```

## Describing stored partitions

The diagnostic interface reads the fits already stored in the curve. It
does not refit them, construct sample distances or select a number of
groups.

``` r

diagnostics <- diagnose_amd(amd_curve)
diagnostics$candidates[, c("c", "amd", "mean_winning_membership")]
#>   c       amd mean_winning_membership
#> 1 2 0.3466353               0.8466353
#> 2 3 0.6309742               0.9643075
#> 3 4 0.6310310               0.8810310
#> 4 5 0.5942833               0.7942833
diagnostics$transitions
#>   from_c to_c c_step    amd_change       ari       nmi from_fragmentation
#> 1      2    3      1  2.843389e-01 0.4365947 0.5302015          0.3333333
#> 2      3    4      1  5.679318e-05 0.8661654 0.9089745          0.1666667
#> 3      4    5      1 -3.674771e-02 0.8502425 0.9238963          0.1444444
#>   to_fragmentation
#> 1        0.1555556
#> 2        0.0000000
#> 3        0.0000000
```

The dictionary in `diagnostics$dictionary` defines each summary.
Membership entropy and top-two gaps describe membership definition, not
density or geometric compactness. Agreement between adjacent partitions
is not stability under sample resampling. The default ambiguity gap is a
descriptive convention, not a universal cutoff. Diagnostics not measured
are listed explicitly in `diagnostics$unavailable`.

## Spectral-adaptive fuzzifier, streaming curves, and VI verification (v0.5.0)

In higher effective dimensions ($`D_{\mathrm{bulk}} > 4`$), fixed
$`m = 2`$ fuzzy $`c`$-means can suffer from barycentric prototype
collapse unless mode separation scales accordingly
($`D_{\mathrm{bulk}} > 4`$ is necessary, not sufficient, for
$`m^\star < 2`$). Version 0.5.0 introduces
[`compute_adaptive_fuzzifier()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_adaptive_fuzzifier.md)
(and `compute_amd_curve(..., m = "adaptive")`), linear-memory per-pass
streaming curves via
[`compute_canonical_m2_curve_streaming()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compute_canonical_m2_curve_streaming.md),
pure-R inference for external `amd_predictor_bundle_v430.rds` bundles
delivering two logistic correctness calibrators (`one/several` and
`exact-K`) and contiguous five-band
($`K \in \{1\}, \{2,3\}, \{4..6\}, \{7..9\}, \{10..16\}`$) true-$`K`$
band-conditional **Mondrian Ordinal Hulls** $`I_M^{0.90}(X)`$ (whose
finite-sample per-true-band split-conformal coverage $`\ge 1 - \alpha`$
holds under within-band exchangeability of the true-label nonconformity
scores with the synthetic `cal_B` calibration scores; raw-matrix
evaluation in R uses R’s native `Mersenne-Twister` stream and
norm-guarded canonical frame, is backed by empirical prospective blind
validation, and is not certified automatically for arbitrary
observational distributions), and strictly non-circular `D -> V -> E`
informative-variable identification and verification via
[`identify_vi_amd()`](https://mmendoza1967.github.io/AMDconfigurations/reference/identify_vi_amd.md)
against count (NB factors plus 1D/2D curved NB manifolds with strict
complement exposure offsets) and continuous (Student-$`t`$ factors,
Sinh–Arcsinh skew-$`t`$ warps, and 1D curved-$`t`$ manifolds) unimodal
envelopes (up to seven count or eight continuous null specifications;
see
[`?identify_vi_amd`](https://mmendoza1967.github.io/AMDconfigurations/reference/identify_vi_amd.md)).
With `block_id`, blocks are the independent units: at least 15 blocks
(6/4/4 in `D`/`V`/`E`) are required, so a study with only six repeatedly
sampled trees has six independent units and cannot be analysed with this
function.

``` r

spec <- compute_adaptive_fuzzifier(X)
c(d_bulk = spec$d_bulk, m_star = spec$m_star)
#> d_bulk m_star 
#>      3      2

adaptive_curve <- compute_amd_curve(
  X, its = 2L, nin = 2L, nsp = 5L, seeds = 1:8,
  m = "adaptive", iter_max = 500L, verbose = FALSE
)
adaptive_curve$settings$m
#> [1] 2

stream_m2 <- compute_canonical_m2_curve_streaming(
  X, c_values = 2:5, n_starts = 4L, seed = 2026L
)
stream_m2
#>         2         3         4         5 
#> 0.3466339 0.6309742 0.6310537 0.5890124
```

## What the fuzzifier `m` does, in plain words

Fuzzy c-means gives every observation a *share* of membership in each
group, and the fuzzifier $`m`$ decides how sharp those shares are: $`m`$
close to 1 gives contrasted shares, a larger $`m`$ blurs them towards
equal shares. The classical value $`m = 2`$ works well when the data
have few independent directions of variation. When many independent
variables are measured, distances between all pairs of observations
become almost equal, and with $`m = 2`$ the prototypes can be drawn
towards the centre of the cloud. Redundant or strongly correlated
variables add little *effective* dimension and do not do this. Since
version 0.6.0 the default `m = "adaptive"` measures that effective
dimension and lowers $`m`$ below 2 only when needed (it returns exactly
2 when that dimension is at most 4, and it can stay at 2 above that); in
small samples it limits how far $`m`$ can fall, so that chance clumps of
points are not mistaken for groups. It is a design rule, not a universal
guarantee. Use `m = 2` explicitly to reproduce earlier analyses.

``` r

adaptive_curve$settings$m
#> [1] 2
amd_curve$settings$m_mode
#> [1] "adaptive"
```

## Showing configurations together with the curve

[`plot_amd_configurations()`](https://mmendoza1967.github.io/AMDconfigurations/reference/plot_amd_configurations.md)
always draws three synchronised panels for one explicit `c`: the AMD
curve, the plane of the two axes that best separate the prototypes (a
*map*: levels are kept) and the disc of directions (a *compass*: size is
ignored and only the direction of each response is shown). Groups that
differ mainly in magnitude overlap on the disc, which is why the three
panels are never offered separately.

``` r

geometry <- plot_amd_configurations(amd_curve, X, c = 3)
```

![](AMDconfigurations_files/figure-html/configurations-plot-1.png)

``` r

round(geometry$between_prototype_energy_pct, 1)
#> [1] 100
```

## New observations, replication and repeated visits

Observations that were not used to fit a curve can be projected onto the
frozen prototypes and frozen $`m`$ without refitting and without
recentring. Because memberships always sum to one, a remote observation
still receives a membership; the distance to the nearest prototype and
the `out_of_coverage` flag reveal it.

``` r

set.seed(11)
X_new <- rbind(
  matrix(rnorm(30, mean = 0, sd = 0.7), ncol = 3),
  matrix(rnorm(30, mean = 8, sd = 0.7), ncol = 3)
)
projection <- project_configurations(X_new, amd_curve, c = 3, ref_data = X)
table(projection$cluster)
#> 
#>  1  2 
#> 10 10
sum(projection$out_of_coverage)
#> [1] 0

comparison <- compare_configuration_replication(
  X_new, amd_curve, c = 3, its = 5, ref_data = X
)
c(ari = comparison$ari, worst_jaccard = comparison$worst_jaccard)
#>           ari worst_jaccard 
#>     0.7757167     0.0000000
```

`ref_data` must keep the original values and row order of the
observations used to fit the curve (this is checked against the stored
fit). The shifts of prototypes and of hard-class means reported by
[`compare_configuration_replication()`](https://mmendoza1967.github.io/AMDconfigurations/reference/compare_configuration_replication.md)
are descriptive summaries: none of them separates population drift from
sampling variation or from the dependence of $`m^\star`$ on the sample
size.

For two visits to the same individuals,
[`test_paired_persistence_centered()`](https://mmendoza1967.github.io/AMDconfigurations/reference/test_paired_persistence_centered.md)
removes the displacement shared by each block (for example a
month-by-cohort cell) and tests, with within-block permutations, whether
individuals keep their position relative to the block.

``` r

set.seed(12)
individual <- matrix(rnorm(40 * 3), ncol = 3)
visit1 <- individual + matrix(rnorm(120, sd = 0.5), ncol = 3)
visit2 <- individual + 2 + matrix(rnorm(120, sd = 0.5), ncol = 3)
test_paired_persistence_centered(visit1, visit2, n_perm = 99L)
#> Centred paired persistence (within-block permutation test)
#>   Individuals evaluated: 40 in 1 block(s); excluded singletons: 0
#>   Centred persistence index: 0.764   one-sided p = 0.0100 (99 permutations)
#>   Mean squared displacement: raw 13.6, centred 1.396 (common block shift 12.2)
```

## Optional model-assisted interpretation

Version 0.4.0 uses the optional drop-37 reader. It uses five fitted
random forests in an external v3 drop-37 bundle; no models are
downloaded or trained by the package. `ranger` and `digest` are needed
only for this workflow. Obtain the model file and its expected SHA-256
from the same trusted release.

``` r

reader <- load_amd_predictor(bundle_path, sha256 = bundle_sha256)
result <- predict_amd(X, reader, seed = 123, verbose = FALSE)
plot(result)
result$proposed_k
result$reference_reliability
result$agreement
result$reliability
```

The reader requires `c=2:14`, 20 principal starts, `m=2`,
`iter_max=2000`, and no scaling or variable selection. A curve already
computed with those settings can be passed as `curve`; the shorter
illustrative curve above cannot. There are also five computational
refits per c for the frozen descriptors, even when the main curve is
reused. These refits do not resample observations.

The proposed K targets the numerically resolved density-mode count used
as the simulation reference, not necessarily the number of generating
components. AMD itself does not estimate a density. The proposal is
separate from the numerical AMD maximum and does not establish the true
number of configurations. Off-grid proposals themselves are labelled
exploratory. Assignments still require the user’s explicit `c`.
Reliability estimates correctness of the emitted one/several-modes
decision and correctness of the exact proposed K, separately; it is not
directly the probability that groups exist.

The drop-37 forests retain 194 raw and 231 processed predictors. Their
own calibrators were fitted on selection only.

The reader estimates the population density-mode count. `proposed_k` is
its proposal; `agreement` describes the five forest votes. Neither
consensus nor the numerical AMD maximum is an automatic scientific
choice of resolution.

`reliability` is `NA` with status
`not_established_for_analysed_distribution`. Continuous own-calibrator
values remain in `reference_reliability`, separately for exact K and
one/several. These are estimates conditional on the reference
simulations, not certified probabilities for a new distribution.
Matching N and D does not establish distributional applicability. A
later prospective bank showed an exact-count confidence excess of 2.40
percentage points; a controlled distribution challenge showed an excess
of 6.18 points. Unanimous forests can share the same error.

Reference values are suppressed by default outside N={150,600},
D={2,6,15}, assessed output support K=1:8, or assessed missingness and
training-constant conditions. `allow_extrapolation=TRUE` exposes
off-grid reference values only; it never certifies applicability or
overrides feature/output guards. No confidence cutoff chooses K. Do not
alter data to match the numerical grid. See
`system.file("READER_EVIDENCE.txt", package="AMDconfigurations")`.

The descriptors include quadratic distance and covariance operations. A
working-memory risk guard runs before new fits; it excludes the loaded
forests and is neither a guaranteed total-memory bound nor a runtime
limit. Partition distances use all observations; global distance
summaries use a seeded sample of 2000 rows when N \> 2000, as required
by the frozen feature definition. The actual count and exact/subsampled
flags are recorded. No additional approximation bypasses the guard. The
manual workflow and stored-partition diagnostics remain usable without
these operations.

## Reproducibility record

The curve stores seeds, objectives, convergence, transformations,
retained variables and the map of complete and omitted rows. It also
links to a process-level software manifest.

``` r

manifest <- amd_reproducibility_manifest()
identical(amd_curve$manifest_id, manifest$manifest_id)
#> [1] TRUE
manifest[c("r_version", "amdconfigurations_version", "e1071_version", "rng_kind")]
#> $r_version
#> [1] "R version 4.6.2 (2026-10-29)"
#> 
#> $amdconfigurations_version
#> [1] "0.6.0"
#> 
#> $e1071_version
#> [1] "1.7.17"
#> 
#> $rng_kind
#> [1] "Mersenne-Twister" "Inversion"        "Rejection"
```

In a production analysis, retrieve the manifest immediately after every
curve and save one copy of each distinct `manifest_id`. Curves sharing
an identifier can share that copy. Each parallel worker, and each
different [`RNGkind()`](https://rdrr.io/r/base/Random.html) used within
a worker, receives its own identifier.

## Current limits

The `mean` and `max` components are preserved for compatibility with
earlier versions. They summarise all starts, including nonconverged
starts, and are not the primary curve or a basis for scientific
selection.

The package does not claim that AMD height, peak sharpness or curve
prominence measures compactness, separation or definition in a universal
sense.
