# Tests for AMDconfigurations 0.6.0: adaptive default, RNG guards, block-aware and
# linear-scale informative-variable options, center guards, frozen projection,
# replication comparison, centred persistence and the combined configuration plot.

two_cluster_data <- function(seed = 601L, n = 40L, sep = 4) {
  set.seed(seed)
  rbind(matrix(rnorm(2L * n, -sep), ncol = 2L), matrix(rnorm(2L * n, sep), ncol = 2L))
}

three_cluster_data <- function(seed = 602L) {
  set.seed(seed)
  rbind(
    matrix(rnorm(90, mean = 0, sd = 0.6), ncol = 3),
    matrix(rnorm(90, mean = 4, sd = 0.6), ncol = 3),
    matrix(rnorm(90, mean = 8, sd = 0.6), ncol = 3)
  )
}

check_rng_guard <- function(run) {
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  saved <- if (existed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (existed) {
      assign(".Random.seed", saved, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(77L)
  before <- get(".Random.seed", envir = .GlobalEnv)
  run()
  expect_identical(get(".Random.seed", envir = .GlobalEnv), before)
  rm(".Random.seed", envir = .GlobalEnv)
  run()
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
}

# -- Block 1: adaptive default --------------------------------------------------

test_that("the default fuzzifier is adaptive and equals 2 in low bulk dimension", {
  X <- two_cluster_data()
  crv <- compute_amd_curve(X, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE)
  expect_identical(crv$settings$m_mode, "adaptive")
  expect_true(is.list(crv$settings$adaptive_spectrum))
  expect_equal(crv$settings$m, 2)
  fixed <- compute_amd_curve(X, its = 2, nin = 2, nsp = 3, seeds = 1:4,
                             verbose = FALSE, m = 2)
  expect_null(fixed$settings$m_mode)
  expect_equal(crv$selected_fits, fixed$selected_fits)
  expect_identical(
    names(formals(compute_amd_curve)),
    c("data", "its", "nin", "nsp", "seeds", "verbose", "plot_curve",
      "open_device", "scale_data", "iter_max", "m", "preselect_top_sd")
  )
  expect_identical(formals(compute_amd_curve)$m, "adaptive")
  expect_identical(formals(assign_configurations)$m, "adaptive")
})

test_that("adaptive m falls below 2 in high effective dimension and reaches assign_configurations", {
  set.seed(603)
  Xh <- rbind(matrix(rnorm(40 * 25, -1), ncol = 25), matrix(rnorm(40 * 25, 1), ncol = 25))
  crv <- compute_amd_curve(Xh, its = 2, nin = 2, nsp = 3, seeds = 1:4,
                           verbose = FALSE, iter_max = 500)
  expect_gt(crv$settings$m, 1)
  expect_lt(crv$settings$m, 2)
  asg <- assign_configurations(Xh, c = 2, its = 2, seeds = 1:2, iter_max = 500,
                               verbose = FALSE)
  expect_identical(asg$settings$m_mode, "adaptive")
  expect_equal(asg$settings$m, crv$settings$m)
  asg2 <- assign_configurations(Xh, c = 2, its = 2, seeds = 1:2, iter_max = 500,
                                m = 2, verbose = FALSE)
  expect_equal(asg2$settings$m, 2)
  expect_null(asg2$settings$m_mode)
})

test_that("adaptive m needs five rows and fails clearly otherwise", {
  set.seed(604)
  tiny <- matrix(rnorm(12), nrow = 4)
  expect_error(
    compute_amd_curve(tiny, its = 1, nin = 2, nsp = 3, seeds = 1:2, verbose = FALSE),
    "at least 5 complete rows"
  )
  expect_error(
    assign_configurations(tiny, c = 2, its = 1, seeds = 1L, verbose = FALSE),
    "at least 5 complete rows"
  )
  expect_error(
    assign_configurations(tiny, c = 2, its = 1, seeds = 1L, m = 1, verbose = FALSE),
    "greater than one"
  )
  ok <- assign_configurations(tiny, c = 2, its = 2, seeds = 1:2, m = 2, verbose = FALSE)
  expect_s3_class(ok, "amd_assignment")
})

# -- Block 2: RNG preservation --------------------------------------------------

test_that("seeded exported functions preserve the caller RNG, present or absent", {
  set.seed(605)
  X80 <- matrix(rnorm(80 * 4), ncol = 4)
  check_rng_guard(function() compute_adaptive_fuzzifier(X80, win_size = 40L))
  X60 <- rbind(matrix(rnorm(30 * 3, -3), ncol = 3), matrix(rnorm(30 * 3, 3), ncol = 3))
  check_rng_guard(function() {
    compute_canonical_m2_curve_streaming(X60, c_values = 2:3, coreset_size = 30L,
                                         n_starts = 2L, seed = 11L)
  })
  X1 <- matrix(rnorm(30 * 2), ncol = 2)
  X2 <- X1 + matrix(rnorm(60, sd = 0.3), ncol = 2)
  check_rng_guard(function() test_paired_persistence_centered(X1, X2, n_perm = 19L))
  X_null <- matrix(rnorm(120 * 8), nrow = 120, ncol = 8)
  check_rng_guard(function() identify_vi_amd(X_null, max_directions = 1L))
})

# -- Block 3: identify_vi_amd upgrades --------------------------------------------

test_that("an explicit non-constant exposure is honoured even when it varies little", {
  set.seed(606)
  n <- 120L; p <- 20L; idx_D <- 1:72
  Y <- matrix(as.double(rpois(n * p, 5)), nrow = n)
  expo <- exp(rnorm(n, sd = 0.02))
  m1 <- AMDconfigurations:::.vi_detect_measurement_regime(Y, idx_D, explicit_exposure = expo)
  expect_true(m1$variable_exposure)
  off <- AMDconfigurations:::.vi_compute_complement_offset(m1, 1:5, idx_D)
  expect_identical(attr(off, "source"), "external_exposure")
  expect_gt(max(abs(off)), 0)
  m0 <- AMDconfigurations:::.vi_detect_measurement_regime(Y, idx_D, explicit_exposure = rep(3, n))
  expect_false(m0$variable_exposure)
})

test_that("block_id builds D/V/E from whole blocks and needs enough blocks", {
  expect_error(
    identify_vi_amd(matrix(rnorm(150 * 10), 150, 10), block_id = rep(1:10, each = 15)),
    "at least 15 distinct blocks"
  )
  expect_error(
    identify_vi_amd(matrix(rnorm(150 * 10), 150, 10), block_id = rep(NA, 150)),
    "block_id"
  )
  b <- rep(sprintf("fam%02d", 1:24), each = 8)
  bs <- AMDconfigurations:::.vi_block_split(b, c(0.6, 0.2, 0.2), split_seed = 5L)
  expect_length(intersect(bs$blocks_D, bs$blocks_V), 0L)
  expect_length(intersect(bs$blocks_D, bs$blocks_E), 0L)
  expect_length(intersect(bs$blocks_V, bs$blocks_E), 0L)
  expect_identical(sort(c(bs$idx_D, bs$idx_V, bs$idx_E)), seq_along(b))
  expect_true(all(table(b[bs$idx_D]) %in% c(0L, 8L)))
})

test_that("block-aware contrast uses the number of blocks as degrees of freedom", {
  set.seed(607)
  b <- rep(1:6, each = 10)
  d <- rnorm(6, 1, 0.2)[b] + rnorm(60, sd = 0.1)
  row <- AMDconfigurations:::.vi_paired_contrast(d, rep(0, 60), 0.05)
  blk <- AMDconfigurations:::.vi_paired_contrast(d, rep(0, 60), 0.05, block_vec = b)
  expect_identical(blk$n_units, 6L)
  expect_identical(blk$df, 5L)
  expect_lt(blk$lower, row$lower)
  expect_length(blk$block_scores, 6L)
})

fast_signal_data <- function() {
  set.seed(20260801L)
  n <- 210L; p <- 16L
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  g <- rep(1:3, length.out = n)
  sh <- rbind(c(rep(-5.5, 4L), rep(-3.0, 4L)),
              c(rep(5.5, 4L), rep(-3.0, 4L)),
              c(rep(0.0, 4L), rep(6.0, 4L)))
  X[, 1:8] <- matrix(rnorm(n * 8L, sd = 0.45), nrow = n, ncol = 8L) + sh[g, ]
  X
}

test_that("identify_vi_amd builds D/V/E from whole blocks and confirms with block contrasts", {
  skip_on_cran()
  X <- fast_signal_data()
  blocks <- rep(sprintf("b%02d", 1:30), each = 7L)
  res <- identify_vi_amd(X, case_id = "t060_block", max_directions = 1L,
                         block_id = blocks, split_seed = 3L)
  expect_s3_class(res, "amd_vi_verification")
  sp <- res$audit$block_split
  expect_length(intersect(sp$blocks_D, sp$blocks_E), 0L)
  expect_length(intersect(sp$blocks_V, sp$blocks_E), 0L)
  expect_length(intersect(sp$blocks_D, sp$blocks_V), 0L)
  expect_true(all(blocks[res$split_indices$E] %in% sp$blocks_E))
  expect_true(all(blocks[res$split_indices$D] %in% sp$blocks_D))
  expect_true(res$signal_supported)
  e <- res$audit$E_confirmations[[1L]]$E_result
  expect_false(is.null(e$block_aggregation_E))
  expect_equal(e$block_aggregation_E$n_blocks_E, sp$n_blocks_E)
  expect_equal(e$E_contrasts[[1L]]$n_units, sp$n_blocks_E)
  expect_equal(e$E_contrasts[[1L]]$df, sp$n_blocks_E - 1L)
})

test_that("linear discovery and the linear AMD check confirm a linear multimodal signal", {
  skip_on_cran()
  X <- fast_signal_data()
  res <- identify_vi_amd(X, case_id = "t060_linear", max_directions = 2L,
                         discovery_scale = "linear", verify_linear_amd = TRUE)
  expect_identical(res$audit$discovery_scale, "linear")
  expect_true(isTRUE(res$audit$verify_linear_amd))
  expect_identical(res$regime, "continuous")
  expect_true(res$signal_supported)
  expect_equal(res$X_selected_linear, res$X_selected)
  lin <- res$audit$E_confirmations[[1L]]$E_result$E_linear_amd
  expect_identical(lin$status, "PASSED")
  expect_gt(lin$max_amd_bulk_excess_E, 0)
  # the confirmed support is a subset of the signal block (at least the five
  # variables the stabilised search also keeps) and contains no background column
  expect_true(length(res$selected_indices) >= 5L)
  expect_true(all(res$selected_indices %in% 1:8))

  # an induced numerical failure of the linear check is not read as "no evidence"
  local_mocked_bindings(
    .amd_v43_compute_curve_core = function(...) stop("induced"),
    .package = "AMDconfigurations"
  )
  res2 <- identify_vi_amd(X, case_id = "t060_linear", max_directions = 1L,
                          verify_linear_amd = TRUE)
  expect_false(res2$signal_supported)
  expect_false(res2$numerically_resolved)
  e2 <- res2$audit$E_confirmations[[1L]]$E_result
  expect_true("LINEAR_EUCLIDEAN_AMD_NUMERICALLY_UNRESOLVED_ON_E" %in% e2$failed_nulls_E)
})

test_that("linear views deflate a unimodal megafactor and keep linear amplitudes", {
  X <- fast_signal_data()
  set.seed(5)
  # a dominant unimodal megafactor with a loading orthogonal to the trimodal signal
  z_mega <- rnorm(nrow(X), sd = 6)
  load_mega <- c(rep(c(1, -1), 4L), rep(1, 8L))
  Xm <- X + outer(z_mega, load_mega)
  meas <- list(regime = "continuous", counts = NULL, variable_exposure = FALSE,
               base_offset = rep(0, nrow(Xm)))
  views <- AMDconfigurations:::.vi_build_linear_views_D(Xm, meas)
  nm <- vapply(views, function(v) v$name, character(1L))
  expect_true("linear_rms" %in% nm)
  expect_true("linear_deflated" %in% nm)
  lin <- views[[which(nm == "linear_rms")]]
  expect_true(isTRUE(lin$linear))
  expect_equal(sqrt(mean(colSums(lin$Z^2) / (nrow(Xm) - 1L))), 1, tolerance = 1e-8)
  # relative column amplitudes are preserved (no per-column standardisation)
  v_in <- apply(Xm, 2L, stats::var)
  v_out <- apply(lin$Z, 2L, stats::var)
  expect_equal(v_out / v_out[[1L]], v_in / v_in[[1L]], tolerance = 1e-8)
  defl <- views[[which(nm == "linear_deflated")]]
  expect_lt(sum(apply(defl$Z, 2L, stats::var)) / ncol(defl$Z), 1.0001)
  expect_lt(abs(stats::cor(defl$Z[, 9], defl$Z[, 10])), 0.25)
})

test_that("X_selected_linear equals counts divided by the confirmed exposure", {
  skip_on_cran()
  # Same random-number sequence as the VI-UNIFIED count fixture in test_vi_unified.R
  set.seed(20260801L)
  n <- 240L
  p <- 40L
  X_cont <- matrix(rt(n * p, df = 5), nrow = n, ncol = p)
  grp <- sample.int(3L, size = n, replace = TRUE)
  shifts <- rbind(rep(-4.0, 8L), rep(0.0, 8L), rep(4.0, 8L))
  X_cont[, 1:8] <- matrix(rnorm(n * 8L, sd = 0.65), nrow = n, ncol = 8L) + shifts[grp, ]
  z1 <- rnorm(n)
  invisible(outer(z1, c(rep(1.6, 12L), rep(0.0, 23L))) + matrix(rnorm(n * 35L), nrow = n, ncol = 35L))
  exp_i <- exp(rnorm(n, mean = 0.0, sd = 0.45))
  rates <- matrix(1.5, nrow = n, ncol = 36L)
  g_cnt <- sample.int(2L, size = n, replace = TRUE)
  rates[g_cnt == 1L, 1:8] <- 0.35
  rates[g_cnt == 2L, 1:8] <- 6.50
  Y <- matrix(rpois(n * 36L, lambda = rates * exp_i), nrow = n, ncol = 36L)
  # Exposure given in other units (x 5): offsets and selection are unchanged and
  # the linear export is the counts divided by the user's own exposure.
  res <- identify_vi_amd(Y, case_id = "t060_cnt", exposure = 5 * exp_i, max_directions = 2L)
  expect_true(res$signal_supported)
  expected <- Y[, res$selected_indices, drop = FALSE] / (5 * exp_i)
  expect_equal(unname(res$X_selected_linear), unname(expected))
  expect_identical(dim(res$X_selected_linear), dim(res$X_selected_amd))
})

# -- Block 4: guards, sensitivity, projection, replication, persistence -----------

test_that("prototype-separation guards flag a near-duplicate center", {
  X <- two_cluster_data()
  crv <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6, verbose = FALSE)
  d <- diagnose_amd(crv)
  expect_true(all(c("min_center_distance", "median_center_distance",
                    "min_to_median_center_ratio", "near_duplicate_centers") %in%
                    names(d$candidates)))
  expect_false(d$candidates$near_duplicate_centers[d$candidates$c == 2L])
  asg <- assign_configurations(crv, c = 2)
  expect_false(asg$center_diagnostics$near_duplicate_centers)
  expect_gt(asg$center_diagnostics$min_center_distance, 1)

  bad <- crv
  bad$selected_fits[["3"]]$centers[2L, ] <- bad$selected_fits[["3"]]$centers[1L, ] + 1e-4
  expect_true(diagnose_amd(bad)$candidates$near_duplicate_centers[d$candidates$c == 3L])
  expect_true(assign_configurations(bad, c = 3)$center_diagnostics$near_duplicate_centers)
})

test_that("block sensitivity of the adaptive fuzzifier leaves the primary result untouched", {
  set.seed(608)
  X <- matrix(rnorm(60 * 20), ncol = 20)
  blk <- rep(1:12, each = 5L)
  s0 <- compute_adaptive_fuzzifier(X)
  s1 <- compute_adaptive_fuzzifier(X, block_id = blk)
  expect_null(s0$block_sensitivity)
  expect_identical(s1[names(s0)], s0)
  bs <- s1$block_sensitivity
  expect_identical(bs$n_unique_blocks, 12L)
  expect_equal(bs$m_star_row_iid, s0$m_star)
  expect_true(is.finite(bs$m_star_block_means))
  s2 <- compute_adaptive_fuzzifier(X, n_effective = 5)
  expect_gte(s2$block_sensitivity$m_star_at_n_effective, s0$m_star - 1e-12)
  expect_error(compute_adaptive_fuzzifier(X, block_id = 1:3), "one entry per row")
  expect_error(compute_adaptive_fuzzifier(X, n_effective = 1), "n_effective")
})

test_that("projection onto frozen configurations is exact, frozen and flags remote points", {
  X <- two_cluster_data()
  crv <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6,
                           verbose = FALSE, scale_data = TRUE)
  fit <- crv$selected_fits[["2"]]
  st <- crv$settings
  phys <- sweep(sweep(fit$centers, 2L, st$scale_scale, "*"), 2L, st$scale_center, "+")

  at_centers <- project_configurations(phys, crv, c = 2)
  expect_equal(unname(at_centers$membership), diag(2), tolerance = 1e-12)
  expect_equal(unname(at_centers$nearest_center_dist), c(0, 0), tolerance = 1e-10)

  mid <- matrix(colMeans(phys), nrow = 1L)
  tie <- project_configurations(mid, crv, c = 2)
  expect_equal(unname(tie$membership[1L, ]), c(0.5, 0.5), tolerance = 1e-10)

  all_rows <- project_configurations(X, crv, c = 2, ref_data = X)
  expect_identical(all_rows$cluster, fit$cluster)
  expect_lt(max(abs(all_rows$membership - fit$membership)), 0.02)
  expect_identical(all_rows$coverage_basis, "empirical_reference_quantile")
  expect_lt(mean(all_rows$out_of_coverage), 0.02)

  remote <- rbind(c(100, 100))
  far <- project_configurations(remote, crv, c = 2, ref_data = X)
  expect_true(far$out_of_coverage)
  expect_equal(sum(far$membership), 1)
  heur <- project_configurations(remote, crv, c = 2)
  expect_identical(heur$coverage_basis, "center_span_heuristic")
  expect_true(heur$out_of_coverage)

  # A shifted sample is never recentred on its own mean: one row gives the same
  # answer as inside a larger sample.
  one <- project_configurations(X[5L, , drop = FALSE], crv, c = 2)
  expect_equal(one$membership[1L, ], all_rows$membership[5L, ], tolerance = 1e-12)
  expect_output(print(far), "Projection onto frozen")
  expect_error(project_configurations(X, crv), "explicit integer")
  expect_error(project_configurations(X, crv, c = 7), "was not evaluated")
})

test_that("replication comparison uses the full denominator and reports both fuzzifiers", {
  X <- two_cluster_data()
  Xnew <- two_cluster_data(seed = 609L, n = 15L)
  crv <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6,
                           verbose = FALSE, scale_data = TRUE)
  cmp <- compare_configuration_replication(Xnew, crv, c = 2, expected_clusters = 1L,
                                           its = 5L, ref_data = X)
  expect_s3_class(cmp, "amd_replication_comparison")
  expect_identical(cmp$n_evaluated, nrow(Xnew))
  expect_identical(cmp$unexpected_projection_count,
                   sum(cmp$projection$cluster != 1L))
  expect_gt(cmp$unexpected_projection_count, 0L)
  expect_gt(cmp$ari, 0.9)
  expect_length(cmp$per_cluster_jaccard, 2L)
  expect_gt(cmp$worst_jaccard, 0.8)
  expect_equal(cmp$fuzzifier_comparison$m_star_ref, crv$settings$m)
  expect_true(is.finite(cmp$fuzzifier_comparison$m_star_new))
  expect_length(cmp$hard_class_mean_shifts_new, 2L)
  expect_length(cmp$hard_class_mean_shifts_vs_ref, 2L)
  expect_output(print(cmp), "Frozen projection versus independent refit")

  state <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else NULL
  invisible(compare_configuration_replication(Xnew, crv, c = 2, its = 3L))
  if (!is.null(state)) {
    expect_identical(get(".Random.seed", envir = .GlobalEnv), state)
  }
})

test_that("centred persistence ignores block shifts and detects retained positions", {
  set.seed(610)
  n <- 48L
  b <- rep(1:6, each = 8L)
  id <- matrix(rnorm(n * 3L), n)
  X1 <- id + matrix(rnorm(n * 3L, sd = 0.4), n)
  X2 <- id + matrix(rnorm(n * 3L, sd = 0.4), n)
  shifts <- matrix(rnorm(6L * 3L, sd = 5), 6L)[b, ]
  r0 <- test_paired_persistence_centered(X1, X2, block_id = b, n_perm = 199L, seed = 5L)
  r1 <- test_paired_persistence_centered(X1, X2 + shifts, block_id = b,
                                         n_perm = 199L, seed = 5L)
  expect_equal(r0$persistence_index_centered, r1$persistence_index_centered,
               tolerance = 1e-10)
  expect_equal(r0$p_value, r1$p_value)
  expect_lt(r0$p_value, 0.02)
  expect_gt(r1$common_block_shift_mean_sq, r0$common_block_shift_mean_sq)
  expect_equal(r1$raw_mean_sq_displacement,
               r1$centered_mean_sq_displacement + r1$common_block_shift_mean_sq,
               tolerance = 1e-8)
  rn <- test_paired_persistence_centered(X1, X2[sample.int(n), ], block_id = b,
                                         n_perm = 199L, seed = 5L)
  expect_lt(abs(rn$persistence_index_centered), 0.5)
  expect_output(print(r0), "Centred paired persistence")
  expect_error(test_paired_persistence_centered(X1, X2[-1, ]), "identical dimensions")
  expect_error(test_paired_persistence_centered(X1, X2, n_perm = 5L), "n_perm")
  expect_error(test_paired_persistence_centered(X1, X2, block_id = seq_len(n)),
               "two or more")
})

# -- Block 5: combined display ----------------------------------------------------

test_that("the combined configuration display draws three panels and restores the device", {
  X <- three_cluster_data()
  crv <- compute_amd_curve(X, its = 3, nin = 2, nsp = 4, seeds = 1:9, verbose = FALSE)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)

  geo3 <- plot_amd_configurations(crv, X, c = 3)
  expect_identical(graphics::par("mfrow"), c(1L, 1L))
  expect_equal(geo3$between_prototype_energy_pct, 100, tolerance = 1e-8)
  expect_true(all(rowSums(geo3$directions_2d^2) <= 1 + 1e-12))
  expect_true(geo3$mean_direction_r2 > 0 && geo3$mean_direction_r2 <= 1)
  expect_identical(nrow(geo3$prototypes_2d), 3L)
  expect_equal(crossprod(geo3$basis), diag(2), tolerance = 1e-10)

  geo2 <- plot_amd_configurations(crv, X, c = 2)
  expect_equal(geo2$between_prototype_energy_pct, 100, tolerance = 1e-8)

  expect_silent(plot(crv, type = "configurations", data = X, c = 3, main = "Test"))
  expect_silent(plot_AMD(crv, type = "configurations", data = X, c = 3))
  expect_error(plot_AMD(crv, type = "configurations"), "requires both data and c")
  expect_error(plot_amd_configurations(crv, X, c = 9), "was not evaluated")
  expect_error(plot_amd_configurations(crv, X[, 1, drop = FALSE], c = 3))
  expect_error(plot_AMD(legacy_amd_curve_fixture(), type = "configurations",
                        data = X, c = 2), "current amd_curve")

  Xu <- X / sqrt(rowSums(X^2))
  crv_u <- compute_amd_curve(Xu, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE)
  geo_u <- plot_amd_configurations(crv_u, Xu, c = 3)
  expect_equal(geo_u$reference_center, rep(0, 3))
})

# -- Round-1 audit regressions (F01-F11) -------------------------------------------

test_that("F01: explicit exposure offsets ignore E and the units of the exposure", {
  set.seed(701)
  n <- 120L; p <- 20L; idx_D <- 1:72
  Y <- matrix(as.double(rpois(n * p, 5)), nrow = n)
  e1 <- rep(c(1e-12, 1.9e-12), length.out = n)
  e1[97:120] <- 1e-12
  e2 <- e1
  e2[97:120] <- 3e-12
  detect <- AMDconfigurations:::.vi_detect_measurement_regime
  offset <- AMDconfigurations:::.vi_compute_complement_offset
  m1 <- detect(Y, idx_D, explicit_exposure = e1)
  m2 <- detect(Y, idx_D, explicit_exposure = e2)
  expect_identical(m1$base_offset[idx_D], m2$base_offset[idx_D])
  o1 <- offset(m1, 1:5, idx_D)
  o2 <- offset(m2, 1:5, idx_D)
  expect_identical(as.double(o1)[idx_D], as.double(o2)[idx_D])
  expect_gt(max(abs(as.double(o1)[idx_D])), 0.3)
  m3 <- detect(Y, idx_D, explicit_exposure = e1 * 1e6)
  expect_equal(as.double(offset(m3, 1:5, idx_D)), as.double(o1), tolerance = 1e-12)
  e3 <- rep(3, n)
  e3[97:120] <- 6
  m4 <- detect(Y, idx_D, explicit_exposure = e3)
  o4 <- offset(m4, 1:5, idx_D)
  expect_identical(attr(o4, "source"), "constant_exposure")
  expect_identical(as.double(o4)[idx_D], rep(0, length(idx_D)))
})

test_that("F03: pruning scores every null alternative on the same held-out rows", {
  set.seed(702)
  n <- 80L; p <- 10L
  g <- rep(1:2, each = 40L)[sample.int(n)]
  X <- matrix(rnorm(n * p, sd = 0.5), n) + ifelse(g == 1L, -2.5, 2.5)
  prune <- AMDconfigurations:::.vi_prune_continuous_support_on_D
  prop <- prune(X, seq_len(p), seed_val = 11L)
  expect_true(length(prop) >= 1L)
  expect_true(all(lengths(prop) >= 4L))
  # strongly bimodal in every column: the proposals must keep most of the block
  expect_gte(max(lengths(prop)), 8L)
  prop_lin <- prune(X, seq_len(p), seed_val = 11L, discovery_scale = "linear")
  expect_true(any(vapply(prop_lin, function(v) identical(v, seq_len(p)), logical(1L))))
  prop_blk <- prune(X, seq_len(p), seed_val = 11L, block_D = rep(1:20, each = 4L))
  expect_true(length(prop_blk) >= 1L)

  # Deterministic asymmetric-fold counterexample (has_bK differs between folds):
  # odd rows carry isotropic axis residuals, even rows a rank-one residual.
  X_asym <- matrix(0, nrow = 80L, ncol = 10L)
  a <- 0.5 * sqrt(10)
  for (cl in 1:2) {
    centre <- if (cl == 1L) -2.5 else 2.5
    odd_rows <- seq(1L, 79L, by = 2L)[((cl - 1L) * 20L + 1L):(cl * 20L)]
    even_rows <- seq(2L, 80L, by = 2L)[((cl - 1L) * 20L + 1L):(cl * 20L)]
    for (k in 1:20) {
      j <- ((k - 1L) %% 10L) + 1L
      res_o <- numeric(10L)
      res_o[j] <- if (k <= 10L) a else -a
      X_asym[odd_rows[k], ] <- centre + res_o
      X_asym[even_rows[k], ] <- centre + (if (k <= 10L) 1.2 else -1.2) * rep(c(1, -1), 5L)
    }
  }
  prop_asym <- prune(X_asym, 1:10, seed_val = 11L)
  expect_true(any(vapply(prop_asym, function(v) identical(v, 1:10), logical(1L))))

  # linear count pruning never returns fewer than five columns
  set.seed(703)
  Y_cnt <- matrix(rpois(60 * 12, 8), nrow = 60L)
  Y_cnt[1:30, 1:8] <- Y_cnt[1:30, 1:8] + 12L
  prune_cnt <- AMDconfigurations:::.vi_prune_count_support_on_D
  pc <- prune_cnt(Y_cnt, rep(0, nrow(Y_cnt)), 1:12, discovery_scale = "linear")
  expect_true(all(lengths(pc) >= 5L))
  expect_true(any(vapply(pc, function(v) identical(v, 1:12), logical(1L))))
})

test_that("F04: variables are matched by name and contradictory schemas are rejected", {
  set.seed(703)
  A <- c(rnorm(30, -4), rnorm(30, 4))
  B <- rnorm(60)
  Z <- rnorm(60, sd = 0.01)
  Z[7] <- NA_real_
  X5 <- cbind(A = A, B = B, Z = Z)
  expect_warning(
    crv <- compute_amd_curve(X5, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE,
                             preselect_top_sd = 2L),
    "omitted"
  )
  expect_identical(crv$omitted_rows, 7L)
  expect_identical(crv$settings$retained_column_names, c("A", "B"))
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)

  # reference rows are recovered exactly as fitted (row 7 is not reinstated)
  Xnew <- cbind(A = c(-4, 4), B = c(0, 0), Z = c(0, 0))
  pj <- project_configurations(Xnew, crv, c = 2, ref_data = X5)
  expect_identical(nrow(pj$membership), 2L)
  geo <- plot_amd_configurations(crv, X5, c = 2)
  expect_identical(nrow(geo$points_2d), 59L)

  bad <- cbind(B = B, C = rnorm(60))
  expect_error(project_configurations(bad, crv, c = 2), "missing required reference variable")
  expect_error(plot_amd_configurations(crv, cbind(B = B, C = rnorm(60), A = A)[, c("B", "C")], c = 2),
               "missing required reference variable")
  dup <- cbind(A = A, A = B)
  expect_error(project_configurations(dup, crv, c = 2), "duplicate")
  expect_error(project_configurations(Xnew, crv, c = 2, ref_data = X5[1:10, ]),
               "row count does not match")
  # a perturbed reference matrix is recognised by the plot
  X5b <- X5
  X5b[1, "A"] <- X5b[1, "A"] + 5
  expect_error(plot_amd_configurations(crv, X5b, c = 2), "do not match")
})

test_that("F05: frozen distances are exact and translation invariant", {
  mem <- AMDconfigurations:::.amd_frozen_memberships
  r1 <- mem(matrix(c(1e-8, 0), nrow = 1L), rbind(c(0, 0), c(1e-8, 0)), 2)
  expect_equal(unname(r1$U[1L, ]), c(0, 1))
  r2 <- mem(matrix(c(1e9 + 3, 0), nrow = 1L), rbind(c(1e9, 0), c(1e9 + 1, 0)), 2)
  expect_equal(unname(r2$dist[1L, ]), c(3, 2))
  expect_equal(unname(r2$U[1L, 2L]), (1 / 4) / (1 / 4 + 1 / 9))
  r3 <- mem(matrix(c(1e-200, 0), nrow = 1L), rbind(c(0, 0), c(3e-200, 0)), 2)
  expect_equal(unname(r3$dist[1L, ]), c(1e-200, 2e-200))
  expect_equal(sum(r3$U), 1)

  fake <- structure(list(
    c = 2L, centers = rbind(c(1e9, 0), c(1e9 + 1, 0)), cluster = c(1L, 2L),
    membership = diag(2), complete_rows = 1:2, omitted_rows = integer(0),
    settings = list(m = 2, scaled = FALSE, retained_columns = 1:2,
                    input_column_count = 2L, retained_column_names = NULL)
  ), class = "amd_assignment")
  pj <- project_configurations(matrix(c(1e9 + 3, 0), nrow = 1L), fake)
  expect_equal(unname(pj$nearest_center_dist), 2)
  expect_true(pj$out_of_coverage)

  cd <- AMDconfigurations:::.amd_compute_center_diagnostics
  base <- rbind(c(0, 0), c(1, 0), c(0, 1))
  dup <- rbind(c(0, 0), c(1e-6, 0), c(1, 1))
  expect_identical(cd(base)$near_duplicate_centers, cd(sweep(base, 2L, c(1e9, 1e9), "+"))$near_duplicate_centers)
  expect_false(cd(sweep(base, 2L, c(1e9, 1e9), "+"))$near_duplicate_centers)
  expect_true(cd(sweep(dup, 2L, c(1e9, 1e9), "+"))$near_duplicate_centers)
})

test_that("F06: the replication comparison works with a single variable", {
  set.seed(704)
  x <- matrix(c(rnorm(40, -4), rnorm(40, 4)), ncol = 1L)
  xn <- matrix(c(rnorm(15, -4), rnorm(15, 4)), ncol = 1L)
  crv <- compute_amd_curve(x, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE)
  cmp <- compare_configuration_replication(xn, crv, c = 2, its = 3L, ref_data = x)
  expect_length(cmp$hard_class_mean_shifts_new, 2L)
  expect_length(cmp$hard_class_mean_shifts_vs_ref, 2L)
  expect_length(cmp$hard_class_mean_shifts_refit_vs_ref, 2L)
  expect_gt(cmp$ari, 0.9)
  cmp2 <- compare_configuration_replication(xn, crv, c = 2, its = 3L)
  expect_null(cmp2$hard_class_mean_shifts_vs_ref)
  # an empty class on the new sample is reported as NA, not as an error
  one_side <- matrix(rnorm(20, -4), ncol = 1L)
  cmp3 <- compare_configuration_replication(one_side, crv, c = 2, its = 3L)
  expect_true(anyNA(cmp3$per_cluster_jaccard) || cmp3$worst_jaccard < 1)
})

test_that("F07/F11: unit-vector prototypes keep their separation; plot arguments stay positional", {
  set.seed(705)
  protos <- rbind(c(0.6, 0, 0.8), c(-0.6, 0, 0.8), c(0, 0.6, 0.8))
  Xu <- do.call(rbind, lapply(1:3, function(k) {
    m <- matrix(protos[k, ], nrow = 40L, ncol = 3L, byrow = TRUE) + matrix(rnorm(120, sd = 0.02), 40L)
    m / sqrt(rowSums(m^2))
  }))
  crv <- compute_amd_curve(Xu, its = 3, nin = 2, nsp = 4, seeds = 1:9, verbose = FALSE)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  geo <- plot_amd_configurations(crv, Xu, c = 3)
  expect_equal(geo$reference_center, rep(0, 3))
  expect_equal(geo$between_prototype_energy_pct, 100, tolerance = 1e-8)

  X <- three_cluster_data()
  crv3 <- compute_amd_curve(X, its = 3, nin = 2, nsp = 4, seeds = 1:9, verbose = FALSE)
  g30 <- plot_amd_configurations(crv3, X, c = 3, max_points = 30L)
  g5k <- plot_amd_configurations(crv3, X, c = 3, max_points = 5000L)
  expect_equal(g30$between_prototype_energy_pct, g5k$between_prototype_energy_pct)
  expect_equal(g30$mean_direction_r2, g5k$mean_direction_r2)
  expect_equal(g30$basis, g5k$basis)
  expect_lt(nrow(g30$points_2d), nrow(g5k$points_2d))

  co <- crv3
  co$selected_fits[["2"]]$centers[2L, ] <- co$selected_fits[["2"]]$centers[1L, ]
  co$selected_fits[["2"]]$objective <- NA_real_
  gco <- plot_amd_configurations(co, X, c = 2)
  expect_true(is.na(gco$between_prototype_energy_pct))
  expect_equal(crossprod(gco$basis), diag(2), tolerance = 1e-10)

  expect_silent(plot_AMD(crv3, "curve", FALSE, main = "Positional"))
})

test_that("F08: the linear gate has three explicit outcomes", {
  set.seed(706)
  X <- matrix(rnorm(60 * 4), 60)
  chk <- AMDconfigurations:::.vi_linear_amd_check
  local_mocked_bindings(
    .amd_v43_compute_curve_core = function(...) stop("boom"),
    .package = "AMDconfigurations"
  )
  r <- chk("t", "b", X)
  expect_identical(r$status, "NUMERICALLY_UNRESOLVED")
  expect_false(r$numerical)
  expect_false(r$passed)
  fake <- function(excess) function(...) list(
    c_values = 2:3,
    per_c = list(NULL, list(amd_bulk_excess = excess[[1L]]), list(amd_bulk_excess = excess[[2L]])),
    spectrum = list(m_star = 2, d_bulk = 3)
  )
  local_mocked_bindings(.amd_v43_compute_curve_core = fake(c(-0.1, -0.2)),
                        .package = "AMDconfigurations")
  r2 <- chk("t", "b", X)
  expect_identical(r2$status, "INSUFFICIENT_EXCESS")
  expect_true(r2$numerical)
  expect_false(r2$passed)
  local_mocked_bindings(.amd_v43_compute_curve_core = fake(c(0.1, NA_real_)),
                        .package = "AMDconfigurations")
  expect_identical(chk("t", "b", X)$status, "NUMERICALLY_UNRESOLVED")
  local_mocked_bindings(.amd_v43_compute_curve_core = fake(c(0.1, 0.02)),
                        .package = "AMDconfigurations")
  r4 <- chk("t", "b", X)
  expect_identical(r4$status, "PASSED")
  expect_true(r4$passed)
})

test_that("F09: the block sensitivity reports requested and evaluated effective sizes", {
  set.seed(707)
  X <- matrix(rnorm(60 * 6), ncol = 6)
  s <- compute_adaptive_fuzzifier(X, win_size = 60L, n_effective = 200)
  expect_equal(s$block_sensitivity$n_effective_requested, 200)
  expect_equal(s$block_sensitivity$n_effective_used, 60)
})

test_that("predict_amd v4.3.0 preserves the caller RNG, present or absent, also on error", {
  skip_if_not_installed("digest")
  mnames <- c("mcfadden_listwise", "hgb_trees", "extra_trees", "random_forest", "mlp_smooth")
  bands <- c("B1_K1", "B2_K2_3", "B3_K4_6", "B4_K7_9", "B5_K10_16")
  n_all <- 64L
  stub_forest <- list(n_trees = 2L, roots = c(1L, 2L), feature = c(1L, 6L),
                      threshold = c(0.5, 0.2), left = c(-1L, -3L), right = c(-2L, -4L),
                      leaf_prob = c(0.25, 0.75, 0.30, 0.70))
  stub_hgb <- list(n_trees = 1L, baseline = -0.5, roots = 1L, is_leaf = c(FALSE, TRUE, TRUE),
                   feature = c(11L, 1L, 1L), threshold = c(0.05, 0, 0),
                   missing_left = c(TRUE, TRUE, TRUE), left = c(2L, 0L, 0L),
                   right = c(3L, 0L, 0L), value = c(0, -0.4, 0.8))
  cfg <- AMDconfigurations:::.amd_v43_default_extractor_config()
  cfg$n_starts_main <- 2L; cfg$max_iter_main <- 40L; cfg$n_starts_null <- 2L
  cfg$max_iter_null <- 30L; cfg$n_null_draws <- 3L; cfg$refine_iters <- 2L
  bundle <- list(
    schema = "amd_predictor_bundle_v430",
    feature_contract = "amd_v43_invariant_trajectory_54_plus_10",
    amd_package_version = "0.6.0", created_utc = "2026-12-21T00:00:00Z",
    source_python_code_hash = "x", extractor_config_hash = "x",
    source_pickle_sha256 = paste(rep("a", 64L), collapse = ""),
    extractor_cfg = cfg,
    raw_feature_names = AMDconfigurations:::.amd_v43_feature_names,
    augmented_context_names = AMDconfigurations:::.amd_v43_augmented_context_names,
    all_feature_names = c(AMDconfigurations:::.amd_v43_feature_names,
                          AMDconfigurations:::.amd_v43_augmented_context_names),
    model_names = mnames,
    temperatures = stats::setNames(rep(1, 5L), mnames),
    ensemble_weights = stats::setNames(rep(0.2, 5L), mnames),
    models = list(
      mcfadden_listwise = list(center = rep(0, n_all), scale = rep(1, n_all), beta = rep(0.05, n_all)),
      hgb_trees = stub_hgb, extra_trees = stub_forest, random_forest = stub_forest,
      mlp_smooth = list(center = rep(0, n_all), scale = rep(1, n_all),
                        W1 = matrix(0.01, n_all, 4L), b1 = rep(0, 4L),
                        W2 = matrix(0.01, 4L, 3L), b2 = rep(0, 3L),
                        W3 = matrix(0.02, 3L, 1L), b3 = 0)
    ),
    ood = list(center = rep(0, 14L), scale = rep(1, 14L), cov_inv = diag(1, 14L),
               ref_z = matrix(0, 12L, 14L), calA_scores_sorted = seq(0.5, 6, length.out = 20L)),
    cal_several = list(coef = c(1, -0.2, -0.1), intercept = 0),
    cal_exact_k = list(coef = c(0.8, 0.3, -0.2, -0.1, 0.2, 0.2), intercept = -0.2, n_features = 6L),
    conformal_quantiles = list(
      mondrian_ordinal_q90 = stats::setNames(rep(0.42, 5L), bands),
      mondrian_ordinal_q95 = stats::setNames(rep(0.47, 5L), bands),
      aps_mondrian_q90 = stats::setNames(rep(0.88, 5L), bands),
      aps_mondrian_q95 = stats::setNames(rep(0.94, 5L), bands),
      global_ordinal_q90 = 0.43, global_ordinal_q95 = 0.47),
    contract = list(resolved_target = "operational_filtered_density_mode_count",
                    n_campaign_range = c(45L, 75000L), d_campaign_range = c(2L, 200L))
  )
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(bundle, tf)
  loaded <- load_amd_predictor(tf, sha256 = digest::digest(file = tf, algo = "sha256"))
  set.seed(708)
  X <- rbind(matrix(rnorm(60 * 6, -3), ncol = 6), matrix(rnorm(60 * 6, 3), ncol = 6))
  check_rng_guard(function() predict_amd(X, loaded, seed = 2026L, verbose = FALSE))
  expect_error(predict_amd(X, loaded, seed = -1, verbose = FALSE))
  check_rng_guard(function() try(predict_amd(X, loaded, seed = -1, verbose = FALSE), silent = TRUE))
})

# -- Round-2 audit regressions (R2-01 to R2-07) ------------------------------------

test_that("R2-01: internal pruning folds are whole blocks, also with unbalanced sizes", {
  folds <- AMDconfigurations:::.vi_prune_folds
  sizes <- c(23, 1, 23, 1, 23, 1)
  block_D <- rep(paste0("b", seq_along(sizes)), times = sizes)
  fl <- folds(length(block_D), block_D)
  expect_true(fl$viable)
  expect_gte(length(fl$A), 4L)
  expect_gte(length(fl$B), 4L)
  expect_length(intersect(block_D[fl$A], block_D[fl$B]), 0L)
  expect_identical(sort(c(fl$A, fl$B)), seq_along(block_D))

  # two folds of at least four rows cannot be formed: no row-level fallback
  deg <- c(rep("b1", 30), "b2", "b3")
  fl2 <- folds(32L, deg)
  expect_false(fl2$viable)
  set.seed(709)
  X <- matrix(rnorm(32 * 10), nrow = 32L)
  prune <- AMDconfigurations:::.vi_prune_continuous_support_on_D
  expect_identical(prune(X, 1:10, block_D = deg), list(1:10))
  Y <- matrix(rpois(32 * 10, 5), nrow = 32L)
  prune_cnt <- AMDconfigurations:::.vi_prune_count_support_on_D
  expect_identical(prune_cnt(Y, rep(0, 32L), 1:10, block_D = deg), list(1:10))
})

test_that("R2-01: an unbalanced block design is analysed with disjoint whole-block splits", {
  skip_on_cran()
  sizes16 <- c(23, 1, 23, 1, 23, 1, rep(5, 8), 4, 4)
  blk <- rep(sprintf("b%02d", seq_along(sizes16)), times = sizes16)
  expect_length(blk, 120L)
  ok_seed <- NULL
  for (s in 1:300) {
    sp <- tryCatch(AMDconfigurations:::.vi_block_split(blk, c(0.6, 0.2, 0.2), s),
                   error = function(e) NULL)
    if (!is.null(sp)) { ok_seed <- s; break }
  }
  skip_if(is.null(ok_seed), "no admissible whole-block split found for this design")
  sp <- AMDconfigurations:::.vi_block_split(blk, c(0.6, 0.2, 0.2), ok_seed)
  fl <- AMDconfigurations:::.vi_prune_folds(length(sp$idx_D), blk[sp$idx_D])
  if (isTRUE(fl$viable)) {
    expect_length(intersect(blk[sp$idx_D][fl$A], blk[sp$idx_D][fl$B]), 0L)
  }
  set.seed(711)
  X <- matrix(rnorm(120 * 12), nrow = 120L)
  g <- rep(1:3, length.out = 120L)
  X[, 1:6] <- X[, 1:6] * 0.5 + matrix(c(-4, 0, 4)[g], nrow = 120L, ncol = 6L)
  res <- identify_vi_amd(X, case_id = "t060_r2_blocks", max_directions = 1L,
                         block_id = blk, split_seed = ok_seed)
  bs <- res$audit$block_split
  expect_length(intersect(bs$blocks_D, bs$blocks_E), 0L)
  expect_length(intersect(bs$blocks_V, bs$blocks_E), 0L)
  expect_length(intersect(bs$blocks_D, bs$blocks_V), 0L)
})

test_that("R2-02: a reference with duplicate variable names is rejected everywhere", {
  set.seed(710)
  x1 <- c(rnorm(30, -4), rnorm(30, 4))
  x2 <- rnorm(60)
  Xd <- cbind(A = x1, A = x2)
  crv <- compute_amd_curve(Xd, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE)
  asg <- assign_configurations(Xd, c = 2, its = 2, seeds = 1:2, verbose = FALSE)
  u1 <- rnorm(10); u2 <- rnorm(10)
  newsets <- list(cbind(A = u1, B = u2), cbind(A = u1, A = u2), unname(cbind(u1, u2)))
  for (nd in newsets) {
    expect_error(project_configurations(nd, crv, c = 2), "duplicate|ambiguous")
    expect_error(project_configurations(nd, asg), "duplicate|ambiguous")
    expect_error(compare_configuration_replication(nd, crv, c = 2, its = 2),
                 "duplicate|ambiguous")
  }
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  expect_error(plot_amd_configurations(crv, Xd, c = 2), "duplicate|ambiguous")
})

test_that("R2-03: explicit exposures are not clamped and an absurd range is rejected", {
  set.seed(712)
  n <- 120L; p <- 20L; idx_D <- 1:72
  Y <- matrix(as.double(rpois(n * p, 5)), nrow = n)
  e <- rep(1, n)
  e[1L] <- 1e-14
  detect <- AMDconfigurations:::.vi_detect_measurement_regime
  m1 <- detect(Y, idx_D, explicit_exposure = e)
  expect_equal(exp(m1$base_offset), e / exp(mean(log(e[idx_D]))), tolerance = 1e-10)
  m2 <- detect(Y, idx_D, explicit_exposure = e * 1e20)
  expect_equal(m1$base_offset, m2$base_offset, tolerance = 1e-10)
  e_bad <- e
  e_bad[1L] <- 1e-200
  expect_error(detect(Y, idx_D, explicit_exposure = e_bad), "300 natural-log")

  # the linear view uses the unclamped rates
  meas_D <- list(regime = "count", counts = Y[idx_D, , drop = FALSE],
                 variable_exposure = TRUE, base_offset = m1$base_offset[idx_D])
  views <- AMDconfigurations:::.vi_build_linear_views_D(Y[idx_D, , drop = FALSE], meas_D)
  M <- meas_D$counts / exp(meas_D$base_offset)
  Mc <- sweep(M, 2L, colMeans(M), "-")
  gs <- sqrt(mean(colSums(Mc * Mc) / (nrow(M) - 1L)))
  expect_equal(unname(views[[1L]]$Z), unname(Mc / gs), tolerance = 1e-8)
})

test_that("R2-05: distances of very different orders of magnitude within a row are safe", {
  mem <- AMDconfigurations:::.amd_frozen_memberships
  r <- mem(matrix(1e-200, 1L, 1L), rbind(0, 1), 2)
  expect_true(all(is.finite(r$U)))
  expect_equal(unname(r$U[1L, ]), c(1, 0))
  expect_equal(unname(r$dist[1L, ]), c(1e-200, 1))
  r2 <- mem(matrix(1e-200, 1L, 1L), rbind(0, 1e100), 2)
  expect_true(all(is.finite(r2$U)))
  expect_equal(unname(r2$U[1L, ]), c(1, 0))
  r3 <- mem(matrix(c(0.25, 0), 1L), rbind(c(0, 0), c(1, 0)), 2)
  expect_equal(unname(r3$U[1L, ]), c((1 / 0.0625) / (1 / 0.0625 + 1 / 0.5625),
                                     (1 / 0.5625) / (1 / 0.0625 + 1 / 0.5625)))
})

test_that("R2-06: the configuration plot preserves plane energy and finite direction r^2 at tiny scale (1e-13)", {
  set.seed(713)
  protos <- rbind(c(0.6, 0, 0.8), c(-0.6, 0, 0.8), c(0, 0.6, 0.8))
  Xu <- do.call(rbind, lapply(1:3, function(k) {
    m <- matrix(protos[k, ], nrow = 40L, ncol = 3L, byrow = TRUE) + matrix(rnorm(120, sd = 0.02), 40L)
    m / sqrt(rowSums(m^2))
  }))
  Xt <- Xu * 1e-13
  crv_t <- compute_amd_curve(Xt, its = 3, nin = 2, nsp = 4, seeds = 1:9, verbose = FALSE)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) }, add = TRUE)
  geo <- plot_amd_configurations(crv_t, Xt, c = 3)
  expect_equal(geo$between_prototype_energy_pct, 100, tolerance = 1e-6)
  expect_true(is.finite(geo$mean_direction_r2))
  expect_gte(geo$mean_direction_r2, 0)
  expect_lte(geo$mean_direction_r2, 1 + 1e-12)
})

test_that("R2-07: ref_data with permuted rows is rejected when row names are absent", {
  X <- two_cluster_data()
  crv <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6, verbose = FALSE)
  X_perm <- X[nrow(X):1, ]
  Xnew <- two_cluster_data(seed = 714L, n = 15L)
  expect_error(project_configurations(Xnew, crv, c = 2, ref_data = X_perm), "do not match")
  expect_error(compare_configuration_replication(Xnew, crv, c = 2, its = 2, ref_data = X_perm),
               "do not match")
  expect_silent(project_configurations(Xnew, crv, c = 2, ref_data = X))
})

# -- Round-3 audit closures (R3-02, R3-03, R3-04) ----------------------------------

test_that("R3-02: D+V exposure anchor beyond 300 log units invalidates refit offset and overflow rates fail early", {
  set.seed(801)
  n <- 120L; p <- 12L; idx_D <- 1:72; idx_DV <- 1:96
  Y <- matrix(as.double(rpois(n * p, 5)), nrow = n)
  Y[1L, 1L] <- 10.0

  # Within 300 log units of D anchor (mean_D = 0 -> max|log_e| = 280),
  # yet E rows exceed 300 log units relative to the D+V anchor (mean_DV = 70 -> |-250 - 70| = 320)
  expo_dv <- rep(1.0, n)
  expo_dv[idx_D] <- 1.0
  expo_dv[73:96] <- exp(280.0)
  expo_dv[97:120] <- exp(-250.0)
  detect <- AMDconfigurations:::.vi_detect_measurement_regime
  offset <- AMDconfigurations:::.vi_compute_complement_offset
  m_ok <- detect(Y, idx_D, explicit_exposure = expo_dv)
  expect_true(isTRUE(attr(offset(m_ok, 1:4, idx_D), "valid")))
  expect_false(isTRUE(attr(offset(m_ok, 1:4, idx_DV), "valid")))

  # Near-zero exposure that makes counts / exposure overflow to Inf is rejected
  expo_inf <- rep(1e-308, n)
  expect_error(detect(Y, idx_D, explicit_exposure = expo_inf), "non-finite rates")
})

test_that("R3-03: heuristic coverage threshold avoids dist() overflow at 1e200 and non-finite differences fail clearly", {
  fake_big <- structure(list(
    c = 2L, centers = rbind(c(0, 0), c(1e200, 0)), cluster = c(1L, 2L),
    membership = diag(2), complete_rows = 1:2, omitted_rows = integer(0),
    settings = list(m = 2, scaled = FALSE, retained_columns = 1:2,
                    input_column_count = 2L, retained_column_names = NULL)
  ), class = "amd_assignment")
  pj <- project_configurations(matrix(c(0.5e200, 0), nrow = 1L), fake_big)
  expect_true(is.finite(pj$coverage_threshold))
  expect_equal(pj$coverage_threshold, 1.5e200, tolerance = 1e-12)
  expect_false(pj$out_of_coverage)

  fake_ovf <- structure(list(
    c = 2L, centers = rbind(c(-1e308, 0), c(1e308, 0)), cluster = c(1L, 2L),
    membership = diag(2), complete_rows = 1:2, omitted_rows = integer(0),
    settings = list(m = 2, scaled = FALSE, retained_columns = 1:2,
                    input_column_count = 2L, retained_column_names = NULL)
  ), class = "amd_assignment")
  expect_error(project_configurations(matrix(c(0, 0), nrow = 1L), fake_ovf), "non-finite")
  fake_huge <- structure(list(
    c = 2L, centers = rbind(c(0, 0), c(1e308, 0)), cluster = c(1L, 2L),
    membership = diag(2), complete_rows = 1:2, omitted_rows = integer(0),
    settings = list(m = 2, scaled = FALSE, retained_columns = 1:2,
                    input_column_count = 2L, retained_column_names = NULL)
  ), class = "amd_assignment")
  expect_error(project_configurations(matrix(c(-1e308, 0), nrow = 1L), fake_huge), "non-finite")

  # R4-02: empirical ref_data quantile * extreme finite coverage_mult overflow
  Xref <- two_cluster_data()
  crv_ref <- compute_amd_curve(Xref, its = 2, nin = 2, nsp = 3, seeds = 1:4, verbose = FALSE)
  expect_error(
    project_configurations(Xref[1L, , drop = FALSE], crv_ref, c = 2,
                           ref_data = Xref, coverage_mult = 1e308),
    "non-finite coverage threshold"
  )
})

test_that("R3-04: pruning retains a 4-variable core when excess columns are dropped", {
  set.seed(802)
  n <- 90L; p <- 10L
  g <- rep(1:2, each = 45L)[sample.int(n)]
  X <- matrix(rnorm(n * p, sd = 0.2), nrow = n, ncol = p)
  X[, 1:4] <- X[, 1:4] + ifelse(g == 1L, -4.0, 4.0)
  prune <- AMDconfigurations:::.vi_prune_continuous_support_on_D
  props <- prune(X, seq_len(p), seed_val = 21L)
  expect_true(all(lengths(props) >= 4L))
  expect_true(any(vapply(props, function(v) identical(v, 1:4), logical(1L))))
})
