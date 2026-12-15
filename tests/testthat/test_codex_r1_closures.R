test_that("F01: replacing E preserves D and V; replacing V preserves D discovery", {
  skip_on_cran()
  set.seed(349L)
  X1 <- matrix(as.double(sample.int(5L, size = 120L * 12L, replace = TRUE)), nrow = 120L, ncol = 12L)
  X2 <- X1
  X2[97:120, ] <- matrix(runif(24L * 12L, min = 1.0, max = 7.0), nrow = 24L, ncol = 12L)

  r1 <- identify_vi_amd(X1, case_id = "regime_D_constant", max_directions = 1L)
  r2 <- identify_vi_amd(X2, case_id = "regime_D_constant", max_directions = 1L)

  expect_identical(r1$regime, "count")
  expect_identical(r2$regime, "count")
  expect_identical(r1$audit$screening_pool, r2$audit$screening_pool)
  expect_identical(r1$audit$block_summaries, r2$audit$block_summaries)
  expect_identical(r1$audit$n_V_qualified_blocks, r2$audit$n_V_qualified_blocks)

  # Replacing V rows (73..96) must keep D regime and D block discovery identical
  X3 <- X1
  X3[73:96, ] <- matrix(runif(24L * 12L, min = 1.0, max = 7.0), nrow = 24L, ncol = 12L)
  r3 <- identify_vi_amd(X3, case_id = "regime_D_constant", max_directions = 1L)
  expect_identical(r3$regime, "count")
  expect_identical(r1$audit$screening_pool, r3$audit$screening_pool)
  init_cols_1 <- lapply(r1$audit$block_summaries, `[[`, "initial_columns")
  init_cols_3 <- lapply(r3$audit$block_summaries, `[[`, "initial_columns")
  expect_identical(init_cols_1, init_cols_3)
})

test_that("F04: complement exposure strictly excludes tested block S across D, V, and E", {
  set.seed(202604L)
  n <- 120L; p <- 60L
  idx_D <- 1:72; idx_V <- 73:96; idx_E <- 97:120
  lib_scale <- exp(rnorm(n, mean = 0.0, sd = 0.65))
  Y1 <- matrix(as.double(rpois(n * p, lambda = 4.0 * lib_scale)), nrow = n, ncol = p)
  Y2 <- Y1
  # Perturb 4 columns INSIDE tested block S = 1:10 on E rows by 3x
  Y2[idx_E, 1:4] <- Y2[idx_E, 1:4] * 3.0 + 15.0

  m1 <- AMDconfigurations:::.vi_detect_measurement_regime(Y1, idx_D)
  m2 <- AMDconfigurations:::.vi_detect_measurement_regime(Y2, idx_D)
  expect_true(m1$variable_exposure)
  expect_true(m2$variable_exposure)

  off1 <- AMDconfigurations:::.vi_compute_complement_offset(m1, 1:10, idx_D)
  off2 <- AMDconfigurations:::.vi_compute_complement_offset(m2, 1:10, idx_D)
  expect_true(isTRUE(attr(off1, "valid")))
  expect_equal(as.double(off1), as.double(off2), tolerance = 0.0)

  # Insufficient complement columns cleanly marks offset invalid rather than falling back to S-contaminated base_offset
  Y_small <- Y1[, 1:10, drop = FALSE]
  ms <- AMDconfigurations:::.vi_detect_measurement_regime(Y_small, idx_D)
  off_bad <- AMDconfigurations:::.vi_compute_complement_offset(ms, 1:8, idx_D)
  expect_false(isTRUE(attr(off_bad, "valid")))
})

test_that("F05: Student-t factor mixture reports true convergence and propagates non-convergence", {
  set.seed(202605L)
  Z <- rbind(
    matrix(rnorm(60L * 9L, mean = -2.0), 60L, 9L),
    matrix(rnorm(60L * 9L, mean =  0.0), 60L, 9L),
    matrix(rnorm(60L * 9L, mean =  2.2), 60L, 9L)
  )
  Z <- scale(Z)

  fit_1it <- AMDconfigurations:::.vi_fit_mvt_factor_mixture(Z, k = 3L, d = 1L, max_iter = 1L)
  expect_false(fit_1it$converged)

  fit_def <- AMDconfigurations:::.vi_fit_mvt_factor_mixture(Z, k = 3L, d = 1L)
  expect_true(fit_def$converged)
  expect_lt(fit_def$iterations, 240L)

  ev_unconv <- AMDconfigurations:::.vi_evaluate_continuous_support(
    "f05_test", "b0", 1:9, Z, 1:108, 109:144, include_tier2 = FALSE, max_iter_mvt = 1L
  )
  expect_false(ev_unconv$V_numerical)
  expect_false(ev_unconv$V_tier1_eligible)
})

test_that("F06: partial cfg merges defaults and .Machine$integer.max seed never overflows", {
  set.seed(202606L)
  X_hd <- matrix(rnorm(32L * 80L), nrow = 32L, ncol = 80L)
  sp <- compute_adaptive_fuzzifier(X_hd, cfg = list(c_max = 8L))
  expect_true(is.finite(sp$p_star))
  expect_true(is.finite(sp$m_star))
  expect_gt(sp$m_star, 1.0)
  expect_lte(sp$m_star, 2.0)

  X2 <- rbind(
    matrix(rnorm(40L * 3L, mean = -3.0), 40L, 3L),
    matrix(rnorm(40L * 3L, mean =  3.0), 40L, 3L)
  )
  expect_silent({
    crv <- compute_canonical_m2_curve_streaming(X2, c_values = 2:4, n_starts = 2L, seed = .Machine$integer.max)
  })
  expect_true(all(is.finite(crv)))
})

test_that("F03: canonical frame, spectrum, and trajectory features preserve similarity invariance (N > D and D > N)", {
  skip_on_cran()
  set.seed(202603L)
  # Small-sample difficult N=50, D=15 regime (matching Codex counterexample geometry)
  X_a <- rbind(
    matrix(rnorm(10L * 15L, mean = -2.5), 10L, 15L),
    matrix(rnorm(10L * 15L, mean =  0.0), 10L, 15L),
    matrix(rnorm(10L * 15L, mean =  2.5), 10L, 15L),
    matrix(rnorm(10L * 15L, mean =  5.0), 10L, 15L),
    matrix(rnorm(10L * 15L, mean = -5.0), 10L, 15L)
  )
  Qa <- qr.Q(qr(matrix(rnorm(15L * 15L), 15L, 15L)))
  ba <- rnorm(15L, sd = 25.0)
  X_a_sim <- sweep(3.75 * (X_a %*% Qa), 2L, ba, "+")

  e_a1 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_a, seed = 2026L)
  e_a2 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_a_sim, seed = 2026L)
  expect_equal(e_a1$curve$X_win, e_a2$curve$X_win, tolerance = 1e-12)
  expect_equal(e_a1$curve$spectrum$m_star, e_a2$curve$spectrum$m_star, tolerance = 1e-12)
  expect_equal(e_a1$curve$spectrum$d_bulk, e_a2$curve$spectrum$d_bulk, tolerance = 1e-12)
  # At active resolutions c = 1..8 all 54 descriptors match within O(tol / pooled_null_sd) ~ 3e-5;
  # across over-partitioned c = 9..16 (N = 50 -> ~3 points/cluster) Bezdek tol=1e-6 differs by <= ~0.034
  expect_equal(e_a1$features[1:8, ], e_a2$features[1:8, ], tolerance = 1e-4)
  expect_lt(max(abs(e_a1$features - e_a2$features)), 0.05)

  # High-dimensional D > N regime (N=48, D=70)
  X_b <- matrix(rnorm(48L * 70L), nrow = 48L, ncol = 70L)
  Qb <- qr.Q(qr(matrix(rnorm(70L * 70L), 70L, 70L)))
  bb <- rnorm(70L, sd = 15.0)
  X_b_sim <- sweep(3.75 * (X_b %*% Qb), 2L, bb, "+")

  e_b1 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_b, seed = 2026L)
  e_b2 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_b_sim, seed = 2026L)
  expect_equal(e_b1$curve$X_win, e_b2$curve$X_win, tolerance = 1e-12)
  expect_equal(e_b1$curve$spectrum$m_star, e_b2$curve$spectrum$m_star, tolerance = 1e-12)
  expect_equal(e_b1$curve$spectrum$d_bulk, e_b2$curve$spectrum$d_bulk, tolerance = 1e-12)
  expect_lt(max(abs(e_b1$features - e_b2$features)), 0.025)
})

test_that("R2-F01: sparse rows outside row_quanta lattice (e.g. 1 and sqrt(2)) are rejected in V and E", {
  # Direct unit test of sparse row quantum recovery
  rec_bad <- AMDconfigurations:::.vi_recover_single_row_quantum(c(1.0, sqrt(2.0), rep(0.0, 10L)), 0.5)
  expect_false(rec_bad$compatible)

  rec_single_bad <- AMDconfigurations:::.vi_recover_single_row_quantum(c(sqrt(2.0), rep(0.0, 11L)), 0.5)
  expect_false(rec_single_bad$compatible)

  rec_good <- AMDconfigurations:::.vi_recover_single_row_quantum(c(0.25, 0.375, 0.625, rep(0.0, 9L)), 0.5)
  expect_true(rec_good$compatible)
  expect_equal(rec_good$q, 0.125, tolerance = 1e-12)

  skip_on_cran()
  # End-to-end D -> V -> E test with bimodal compositional row_quanta count signal
  set.seed(202621L)
  n <- 150L; p <- 30L
  g <- rep(c(1L, 2L), length.out = n)
  C_raw <- matrix(rpois(n * p, lambda = 5.0), nrow = n, ncol = p)
  C_raw[g == 1L, 1:8] <- rpois(sum(g == 1L) * 8L, lambda = 22.0) + 8L
  C_raw[g == 2L, 1:8] <- rpois(sum(g == 2L) * 8L, lambda = 0.4)
  row_q <- rep(c(0.25, 0.40, 0.50, 0.80), length.out = n)
  X_base <- C_raw * row_q

  res_clean <- identify_vi_amd(X_base, case_id = "r2_f01_clean", max_directions = 1L)
  expect_identical(res_clean$regime, "count")
  expect_true(res_clean$signal_supported)
  expect_true(res_clean$numerically_resolved)

  # Inject sparse non-lattice row (1, sqrt(2), 0, ..., 0) into E only:
  # D and V must stay identical, E must reject with E_INCOMPATIBLE_WITH_D_COUNT_REGIME
  idx_E_first <- res_clean$split_indices$E[[1L]]
  X_bad_E <- X_base
  X_bad_E[idx_E_first, ] <- c(1.0, sqrt(2.0), rep(0.0, p - 2L))
  res_bad_E <- identify_vi_amd(X_bad_E, case_id = "r2_f01_clean", max_directions = 1L)
  expect_identical(res_clean$audit$screening_pool, res_bad_E$audit$screening_pool)
  expect_identical(res_clean$audit$block_summaries, res_bad_E$audit$block_summaries)
  expect_false(res_bad_E$signal_supported)
  expect_false(res_bad_E$numerically_resolved)
  expect_identical(res_bad_E$audit$E_confirmations[[1L]]$E_result$failed_nulls_E, "E_INCOMPATIBLE_WITH_D_COUNT_REGIME")

  # Inject sparse non-lattice row (1, sqrt(2), 0, ..., 0) into V only:
  # D discovery stays identical, V rejects with V_INCOMPATIBLE_WITH_D_COUNT_REGIME
  idx_V_first <- res_clean$split_indices$V[[1L]]
  X_bad_V <- X_base
  X_bad_V[idx_V_first, ] <- c(1.0, sqrt(2.0), rep(0.0, p - 2L))
  res_bad_V <- identify_vi_amd(X_bad_V, case_id = "r2_f01_clean", max_directions = 1L)
  expect_identical(res_clean$audit$screening_pool, res_bad_V$audit$screening_pool)
  expect_false(res_bad_V$signal_supported)
  expect_false(res_bad_V$numerically_resolved)
  v_statuses <- vapply(res_bad_V$audit$block_summaries, `[[`, character(1L), "V_status")
  expect_true(all(v_statuses == "V_INCOMPATIBLE_WITH_D_COUNT_REGIME"))
})

test_that("R2-F04: compositional row_quanta offset has zero dependence on S in D (including sparse complement rows and activation)", {
  set.seed(202624L)
  n <- 120L; p <- 20L
  idx_D <- 1:72; idx_V <- 73:96; idx_E <- 97:120
  S_cols <- 1:12
  comp_cols <- 13:20

  q_rows <- rep(c(0.25, 0.375, 0.50, 0.75), length.out = n)
  C_mat <- matrix(0.0, nrow = n, ncol = p)
  C_mat[, S_cols] <- matrix(as.double(sample.int(6L, n * length(S_cols), replace = TRUE)), nrow = n)
  # Complement columns have >= 2 positive counts in D/V and exactly 3 equal positive counts in E
  for (i in c(idx_D, idx_V)) {
    C_mat[i, comp_cols[1:5]] <- as.double(sample.int(5L, 5L, replace = TRUE))
  }
  for (i in idx_E) {
    C_mat[i, comp_cols[1:3]] <- 2.0
  }

  X1 <- C_mat * q_rows
  X2 <- X1
  # Double ONLY the tested block S in D; complement 13:20 and all of V, E stay untouched
  X2[idx_D, S_cols] <- 2.0 * X2[idx_D, S_cols]

  m1 <- AMDconfigurations:::.vi_detect_measurement_regime(X1, idx_D)
  m2 <- AMDconfigurations:::.vi_detect_measurement_regime(X2, idx_D)
  expect_identical(m1$quanta_mode, "row_quanta")
  expect_identical(m2$quanta_mode, "row_quanta")

  off1 <- AMDconfigurations:::.vi_compute_complement_offset(m1, S_cols, idx_D)
  off2 <- AMDconfigurations:::.vi_compute_complement_offset(m2, S_cols, idx_D)
  expect_true(isTRUE(attr(off1, "valid")))
  expect_true(isTRUE(attr(off2, "valid")))
  expect_identical(attr(off1, "source"), "strict_complement_exposure")
  expect_identical(attr(off2, "source"), "strict_complement_exposure")
  expect_equal(as.double(off1), as.double(off2), tolerance = 0.0)

  # Variable-exposure activation decision in offset must also ignore S variance in D
  C_const_comp <- matrix(2.0, nrow = n, ncol = p)
  C_const_comp[, comp_cols] <- matrix(as.double(rep(1:4, length.out = n * length(comp_cols))),
                                      nrow = n, ncol = length(comp_cols), byrow = TRUE)
  X_c1 <- C_const_comp
  X_c2 <- C_const_comp
  scale_S <- round(exp(seq(-1.2, 1.5, length.out = length(idx_D))) * 10.0)
  X_c2[idx_D, S_cols] <- sweep(X_c2[idx_D, S_cols, drop = FALSE], 1L, scale_S, "*")

  mc1 <- AMDconfigurations:::.vi_detect_measurement_regime(X_c1, idx_D)
  mc2 <- AMDconfigurations:::.vi_detect_measurement_regime(X_c2, idx_D)
  off_c1 <- AMDconfigurations:::.vi_compute_complement_offset(mc1, S_cols, idx_D)
  off_c2 <- AMDconfigurations:::.vi_compute_complement_offset(mc2, S_cols, idx_D)
  expect_identical(attr(off_c1, "source"), "constant_exposure")
  expect_identical(attr(off_c2, "source"), "constant_exposure")
  expect_equal(as.double(off_c1), rep(0.0, n), tolerance = 0.0)
  expect_equal(as.double(off_c2), rep(0.0, n), tolerance = 0.0)
})

test_that("R2-F05: unconverged d = 1 NB count mixture propagates UNCONVERGED_D_MIXTURE and numerically_resolved = FALSE", {
  skip_on_cran()
  set.seed(202625L)
  n <- 120L; p <- 12L
  # Unimodal count matrix with a tiny 3-cell outlier so d = 0 k >= 2 mixtures fail min_D_cluster = 20
  Y <- matrix(as.double(rpois(n * p, lambda = 4.0)), nrow = n, ncol = p)
  Y[1:3, 1:6] <- 45.0

  real_fit_nb <- AMDconfigurations:::.vi_fit_nb_factor
  local_mocked_bindings(
    .vi_fit_nb_factor = function(Y, offset, k, d, init_kind = "raw", seed_val = 0L,
                                 maxiter_stage1 = 75L, maxiter_stage2 = 90L) {
      if (k >= 2L && d == 1L) {
        return(real_fit_nb(Y, offset, k = k, d = d, init_kind = init_kind,
                           seed_val = seed_val, maxiter_stage1 = 1L, maxiter_stage2 = 1L))
      }
      real_fit_nb(Y, offset, k = k, d = d, init_kind = init_kind,
                  seed_val = seed_val, maxiter_stage1 = maxiter_stage1, maxiter_stage2 = maxiter_stage2)
    },
    .package = "AMDconfigurations"
  )

  res <- identify_vi_amd(Y, case_id = "r2_f05_nb_d1_unconv", max_directions = 1L)
  expect_false(res$signal_supported)
  expect_identical(res$status, "ABSTAIN_NO_V_QUALIFIED_BLOCK")
  expect_false(res$numerically_resolved)
  v_st <- vapply(res$audit$block_summaries, `[[`, character(1L), "V_status")
  expect_true(any(v_st == "UNCONVERGED_D_MIXTURE"))
})

test_that("R2-F03: exact binary unit scaling (2^-50, 2^-85) and near-parallel early rows preserve similarity invariance", {
  skip_on_cran()
  # Codex Counterexample 1: 90 x 3 normal (sd = 0.25) with (-5, 0, 5) on col 1, scaled by 2^-50 and 2^-85
  set.seed(248L)
  X_u <- matrix(rnorm(90L * 3L, sd = 0.25), nrow = 90L, ncol = 3L)
  X_u[, 1L] <- X_u[, 1L] + rep(c(-5.0, 0.0, 5.0), each = 30L)

  e_u0 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_u, seed = 2026L)
  e_u50 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_u * (2.0^(-50)), seed = 2026L)
  e_u85 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_u * (2.0^(-85)), seed = 2026L)

  expect_equal(e_u0$curve$X_win, e_u50$curve$X_win, tolerance = 0.0)
  expect_equal(e_u0$curve$X_win, e_u85$curve$X_win, tolerance = 0.0)
  expect_equal(e_u0$features, e_u50$features, tolerance = 0.0)
  expect_equal(e_u0$features, e_u85$features, tolerance = 0.0)
  expect_equal(ncol(e_u85$curve$X_win), 3L)
  expect_gt(min(svd(e_u85$curve$X_win)$d), 0.1)

  bnd_path <- normalizePath(
    file.path("..", "..", "..", "models", "amd_predictor_bundle_v430.rds"),
    winslash = "/", mustWork = FALSE
  )
  if (file.exists(bnd_path) && requireNamespace("digest", quietly = TRUE)) {
    rdr <- load_amd_predictor(
      bnd_path,
      sha256 = "3c2e205100cfc4788661747b8cd033f746f4ab595088376356fd4ec45e339dcf"
    )
    p_u0 <- predict_amd(X_u, rdr, seed = 2026L, verbose = FALSE)
    p_u50 <- predict_amd(X_u * (2.0^(-50)), rdr, seed = 2026L, verbose = FALSE)
    p_u85 <- predict_amd(X_u * (2.0^(-85)), rdr, seed = 2026L, verbose = FALSE)
    p_u1018 <- predict_amd(X_u * (2.0^1018), rdr, seed = 2026L, verbose = FALSE)
    p_um1000 <- predict_amd(X_u * (2.0^(-1000)), rdr, seed = 2026L, verbose = FALSE)
    expect_identical((X_u * (2.0^1018)) / (2.0^1018), X_u)
    expect_identical((X_u * (2.0^(-1000))) * (2.0^1000), X_u)
    expect_identical(p_u0$proposed_k, 3L)
    expect_identical(p_u50$proposed_k, p_u0$proposed_k)
    expect_identical(p_u85$proposed_k, p_u0$proposed_k)
    expect_identical(p_u1018$proposed_k, p_u0$proposed_k)
    expect_identical(p_um1000$proposed_k, p_u0$proposed_k)
    expect_identical(p_u50$primary_conformal_interval_90, p_u0$primary_conformal_interval_90)
    expect_identical(p_u85$primary_conformal_interval_90, p_u0$primary_conformal_interval_90)
    expect_identical(p_u1018$primary_conformal_interval_90, p_u0$primary_conformal_interval_90)
    expect_identical(p_um1000$primary_conformal_interval_90, p_u0$primary_conformal_interval_90)
    expect_identical(p_u50$primary_conformal_interval_95, p_u0$primary_conformal_interval_95)
    expect_identical(p_u85$primary_conformal_interval_95, p_u0$primary_conformal_interval_95)
    expect_identical(p_u1018$primary_conformal_interval_95, p_u0$primary_conformal_interval_95)
    expect_identical(p_um1000$primary_conformal_interval_95, p_u0$primary_conformal_interval_95)
    expect_equal(p_u50$posterior, p_u0$posterior, tolerance = 0.0)
    expect_equal(p_u85$posterior, p_u0$posterior, tolerance = 0.0)
    expect_equal(p_u1018$posterior, p_u0$posterior, tolerance = 0.0)
    expect_equal(p_um1000$posterior, p_u0$posterior, tolerance = 0.0)
  }
  e_u1018 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_u * (2.0^1018), seed = 2026L)
  e_um1000 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_u * (2.0^(-1000)), seed = 2026L)
  expect_equal(e_u1018$curve$X_win, e_u0$curve$X_win, tolerance = 0.0)
  expect_equal(e_u1018$features, e_u0$features, tolerance = 0.0)
  expect_equal(e_um1000$curve$X_win, e_u0$curve$X_win, tolerance = 0.0)
  expect_equal(e_um1000$features, e_u0$features, tolerance = 0.0)

  # Codex Counterexample 2: 60 x 3 well-conditioned matrix whose first two rows are nearly parallel
  set.seed(202623L)
  X_p <- matrix(rnorm(60L * 3L), nrow = 60L, ncol = 3L)
  X_p <- sweep(X_p, 2L, colMeans(X_p), "-")
  # Force row 2 to be nearly collinear with row 1 (residual ~ 1e-8) while matrix remains well-conditioned
  X_p[2L, ] <- 1.35 * X_p[1L, ] + c(1e-8, -0.7e-8, 0.5e-8)
  Qp <- qr.Q(qr(matrix(c(0.6, -0.8, 0.1, 0.7, 0.5, -0.4, 0.3, 0.2, 0.9), 3L, 3L)))
  bp <- c(12.5, -7.25, 3.125)
  X_p_sim <- sweep(3.75 * (X_p %*% Qp), 2L, bp, "+")

  ep1 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_p, seed = 2026L)
  ep2 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_p_sim, seed = 2026L)
  expect_lt(max(abs(ep1$curve$X_win - ep2$curve$X_win)), 1e-12)
  expect_equal(ep1$curve$spectrum$m_star, ep2$curve$spectrum$m_star, tolerance = 1e-12)
  expect_equal(ep1$curve$spectrum$d_bulk, ep2$curve$spectrum$d_bulk, tolerance = 1e-12)
})

test_that("R3-F01 & R3-F03: E checks comp_compatible of the actual refitted DV offset; V checks row compatibility before complement insufficiency", {
  skip_on_cran()
  # R3-F01 exact counterexample: row 122 in E compatible with D complement rule (0.40)
  # but incompatible with refitted D+V complement rule (0.45)
  set.seed(202621L)
  n <- 150L; p <- 30L
  g <- rep(c(1L, 2L), length.out = n)
  C_raw <- matrix(rpois(n * p, lambda = 5.0), nrow = n, ncol = p)
  C_raw[g == 1L, 1:8] <- rpois(sum(g == 1L) * 8L, lambda = 22.0) + 8L
  C_raw[g == 2L, 1:8] <- rpois(sum(g == 2L) * 8L, lambda = 0.4)
  row_q <- rep(c(0.25, 0.40, 0.50, 0.80), length.out = n)
  X_r3 <- C_raw * row_q
  X_r3[122L, ] <- 0.0
  X_r3[122L, c(3L, 29L, 30L)] <- c(0.4, 4.0, 4.4)

  res_r3_e <- identify_vi_amd(X_r3, case_id = "r2_f01_clean", max_directions = 1L)
  expect_false(res_r3_e$signal_supported)
  expect_identical(res_r3_e$status, "E_NOT_CONFIRMED")
  expect_false(res_r3_e$numerically_resolved)
  expect_identical(
    res_r3_e$audit$E_confirmations[[1L]]$E_result$failed_nulls_E,
    "E_INCOMPATIBLE_WITH_D_COUNT_REGIME"
  )

  # 003-F01 reciprocal case: row 122 incompatible with D's complement rule (0.40)
  # but compatible with the refitted D+V complement rule (0.45) MUST NOT be vetoed
  # by D's preliminary complement mask and MUST confirm cleanly on E
  X_r3_ok <- C_raw * row_q
  X_r3_ok[122L, ] <- 0.0
  X_r3_ok[122L, c(3L, 29L, 30L)] <- c(0.45, 4.5, 4.95)
  res_r3_ok <- identify_vi_amd(X_r3_ok, case_id = "r2_f01_clean", max_directions = 1L)
  expect_true(res_r3_ok$signal_supported)
  expect_identical(res_r3_ok$status, "E_CONFIRMED")
  expect_true(res_r3_ok$numerically_resolved)

  # R3-F03 exact counterexample: 150 x 8 row_quanta matrix with incompatible row 91 in V
  # must report V_INCOMPATIBLE_WITH_D_COUNT_REGIME and numerically_resolved = FALSE
  # even when complement columns are insufficient
  C8 <- matrix(2.0, nrow = 150L, ncol = 8L)
  C8[seq(1L, 150L, by = 2L), 1:7] <- 18.0
  C8[seq(2L, 150L, by = 2L), 1:7] <- rep(c(1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0), each = 75L)
  X8 <- C8 * row_q
  X8[91L, ] <- c(1.0, sqrt(2.0), rep(0.0, 6L))

  res_r3_v <- identify_vi_amd(X8, case_id = "r3_f03_v_incomp", max_directions = 1L)
  expect_false(res_r3_v$signal_supported)
  expect_false(res_r3_v$numerically_resolved)
  v_st8 <- vapply(res_r3_v$audit$block_summaries, `[[`, character(1L), "V_status")
  expect_true(all(v_st8 == "V_INCOMPATIBLE_WITH_D_COUNT_REGIME"))
})

test_that("R3-F02: reference-row shifted centering makes reversible large translations (2^16, 2^30) bit-exact", {
  skip_on_cran()
  set.seed(248L)
  X_dyad <- matrix(sample(-60:60, 270L, replace = TRUE) / 64.0, nrow = 90L, ncol = 3L)
  Y_16 <- X_dyad + (2.0^16)
  Y_30 <- X_dyad + (2.0^30)
  expect_identical(Y_16 - (2.0^16), X_dyad)
  expect_identical(Y_30 - (2.0^30), X_dyad)

  e0 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_dyad, seed = 2026L)
  e16 <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_16, seed = 2026L)
  e30 <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_30, seed = 2026L)

  expect_equal(e16$curve$X_win, e0$curve$X_win, tolerance = 0.0)
  expect_equal(e30$curve$X_win, e0$curve$X_win, tolerance = 0.0)
  expect_equal(e16$features, e0$features, tolerance = 0.0)
  expect_equal(e30$features, e0$features, tolerance = 0.0)
})

test_that("003-F02 & 003-R3-N02: large constant columns never erase small variable columns under exact binary scaling or translation", {
  set.seed(248L)
  X_u <- matrix(rnorm(270L, sd = 0.25), nrow = 90L, ncol = 3L)
  X_u[, 1L] <- X_u[, 1L] + rep(c(-5.0, 0.0, 5.0), each = 30L)

  # Codex 003-R2 exact counterexample: cbind(2^950, 2^-650 * X_u) vs 2 * X and +2^950 translation
  X_mix <- cbind(2.0^950, (2.0^(-650)) * X_u)
  Y_mix <- 2.0 * X_mix
  Z_mix <- cbind(X_mix[, 1L] + (2.0^950), X_mix[, 2:4, drop = FALSE])
  expect_identical(Y_mix / 2.0, X_mix)
  expect_identical(Z_mix[, 1L] - (2.0^950), X_mix[, 1L])

  # Fast unit normalization check (runs on CRAN in < 0.05s), including explicit fast -> factored crossing (003-R3-N02)
  st_m0 <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(X_mix)
  st_m2 <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(Y_mix)
  st_mz <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(Z_mix)
  std_m0 <- AMDconfigurations:::.amd_v43_standardize_matrix(X_mix, st_m0$mu, st_m0$rms)
  std_m2 <- AMDconfigurations:::.amd_v43_standardize_matrix(Y_mix, st_m2$mu, st_m2$rms)
  std_mz <- AMDconfigurations:::.amd_v43_standardize_matrix(Z_mix, st_mz$mu, st_mz$rms)
  expect_equal(std_m2, std_m0, tolerance = 0.0)
  expect_equal(std_mz, std_m0, tolerance = 0.0)

  X_cross_fast <- cbind(2.0^950, (2.0^(-899)) * X_u)
  Y_cross_fact <- 0.5 * X_cross_fast
  st_cf <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(X_cross_fast)
  st_ct <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(Y_cross_fact)
  expect_identical(attr(st_cf$mu, "norm_mode", exact = TRUE), "fast")
  expect_identical(attr(st_ct$mu, "norm_mode", exact = TRUE), "factored")
  expect_equal(
    AMDconfigurations:::.amd_v43_standardize_matrix(Y_cross_fact, st_ct$mu, st_ct$rms),
    AMDconfigurations:::.amd_v43_standardize_matrix(X_cross_fast, st_cf$mu, st_cf$rms),
    tolerance = 0.0
  )

  # Subnormal single-ULP variation (2^-1074) next to O(1) constant column must normalize finitely
  X_subn <- cbind(rep(1.0, 90L), rep(2.0^(-1022), 90L))
  X_subn[90L, 2L] <- X_subn[90L, 2L] + (2.0^(-1074))
  st_subn <- AMDconfigurations:::.amd_v43_streaming_mean_and_rms(X_subn)
  X_subn_std <- AMDconfigurations:::.amd_v43_standardize_matrix(X_subn, st_subn$mu, st_subn$rms)
  expect_true(all(is.finite(X_subn_std)))
  expect_equal(sqrt(mean(rowSums(X_subn_std * X_subn_std))), 1.0, tolerance = 1e-12)

  # Identically constant zero-variation matrix must raise an explicit error rather than silent K = 1
  expect_error(
    compute_adaptive_fuzzifier(matrix(7.0, nrow = 40L, ncol = 3L)),
    "zero variation"
  )

  skip_on_cran()
  # Full 54-feature trajectory and external RDS regressions (run whenever NOT_CRAN=true)
  X_633 <- cbind(2.0^950, (2.0^(-633)) * X_u)
  Y_633 <- 2.0 * X_633
  X_bnd <- cbind(2.0^950, (2.0^(-900)) * X_u)
  Y_bnd <- 0.5 * X_bnd

  em0 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_mix, seed = 2026L)
  em2 <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_mix, seed = 2026L)
  emz <- AMDconfigurations:::.amd_v43_extract_candidate_features(Z_mix, seed = 2026L)
  expect_equal(em2$curve$X_win, em0$curve$X_win, tolerance = 0.0)
  expect_equal(emz$curve$X_win, em0$curve$X_win, tolerance = 0.0)
  expect_equal(em2$features, em0$features, tolerance = 0.0)
  expect_equal(emz$features, em0$features, tolerance = 0.0)

  e633_0 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_633, seed = 2026L)
  e633_2 <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_633, seed = 2026L)
  expect_equal(e633_2$curve$X_win, e633_0$curve$X_win, tolerance = 0.0)
  expect_equal(e633_2$features, e633_0$features, tolerance = 0.0)

  ec_fast <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_cross_fast, seed = 2026L)
  ec_fact <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_cross_fact, seed = 2026L)
  expect_identical(attr(ec_fast$curve$mu, "norm_mode", exact = TRUE), "fast")
  expect_identical(attr(ec_fact$curve$mu, "norm_mode", exact = TRUE), "factored")
  expect_equal(ec_fact$curve$X_win, ec_fast$curve$X_win, tolerance = 0.0)
  expect_equal(ec_fact$features, ec_fast$features, tolerance = 0.0)

  eb0 <- AMDconfigurations:::.amd_v43_extract_candidate_features(X_bnd, seed = 2026L)
  ebh <- AMDconfigurations:::.amd_v43_extract_candidate_features(Y_bnd, seed = 2026L)
  expect_equal(ebh$curve$X_win, eb0$curve$X_win, tolerance = 0.0)
  expect_equal(ebh$features, eb0$features, tolerance = 0.0)

  # Public predict_amd() end-to-end with external v4.3.0 RDS bundle
  bnd_path <- normalizePath(
    file.path("..", "..", "..", "models", "amd_predictor_bundle_v430.rds"),
    winslash = "/", mustWork = FALSE
  )
  if (file.exists(bnd_path) && requireNamespace("digest", quietly = TRUE)) {
    rdr <- load_amd_predictor(
      bnd_path,
      sha256 = "3c2e205100cfc4788661747b8cd033f746f4ab595088376356fd4ec45e339dcf"
    )
    pm0 <- predict_amd(X_mix, rdr, seed = 2026L, verbose = FALSE)
    pm2 <- predict_amd(Y_mix, rdr, seed = 2026L, verbose = FALSE)
    pmz <- predict_amd(Z_mix, rdr, seed = 2026L, verbose = FALSE)
    expect_identical(pm0$proposed_k, 3L)
    expect_identical(pm2$proposed_k, 3L)
    expect_identical(pmz$proposed_k, 3L)
    expect_identical(pm0$primary_conformal_interval_90, 3:5)
    expect_identical(pm2$primary_conformal_interval_90, 3:5)
    expect_identical(pmz$primary_conformal_interval_90, 3:5)
    expect_identical(pm0$primary_conformal_interval_95, 3:8)
    expect_identical(pm2$primary_conformal_interval_95, 3:8)
    expect_identical(pmz$primary_conformal_interval_95, 3:8)
    expect_equal(pm2$posterior, pm0$posterior, tolerance = 0.0)
    expect_equal(pmz$posterior, pm0$posterior, tolerance = 0.0)
    expect_error(predict_amd(matrix(7.0, nrow = 40L, ncol = 3L), rdr, verbose = FALSE), "zero variation")
  }
})
