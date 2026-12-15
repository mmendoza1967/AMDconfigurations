test_that("compute_adaptive_fuzzifier is similarity-invariant and monotone in bulk dimension", {
  set.seed(20261214L)
  X_low <- matrix(rnorm(300 * 3), nrow = 300, ncol = 3)
  sp_low <- compute_adaptive_fuzzifier(X_low, seed = 101L)
  expect_equal(sp_low$m_star, 2.0, tolerance = 1e-12)
  expect_true(sp_low$d_bulk >= 1.0 && sp_low$d_bulk <= 3.0)

  X_hi <- matrix(rnorm(360 * 50), nrow = 360, ncol = 50)
  qr_q <- qr.Q(qr(matrix(rnorm(50 * 50), nrow = 50, ncol = 50)))
  shift_v <- rnorm(50, sd = 25)
  X_hi_sim <- sweep(4.25 * (X_hi %*% qr_q), 2L, shift_v, "+")

  rng_before <- .Random.seed
  sp1 <- compute_adaptive_fuzzifier(X_hi, seed = 2026L)
  expect_identical(.Random.seed, rng_before)
  sp2 <- compute_adaptive_fuzzifier(X_hi_sim, seed = 2026L)

  expect_true(sp1$m_star > 1.0 && sp1$m_star < 1.5)
  expect_equal(sp1$m_star, sp2$m_star, tolerance = 1e-11)
  expect_equal(sp1$d_bulk, sp2$d_bulk, tolerance = 1e-11)
})

test_that("compute_amd_curve supports m = 'adaptive' without altering its 12-argument signature", {
  set.seed(404L)
  X <- rbind(
    matrix(rnorm(80 * 12, mean = 0.0), ncol = 12),
    matrix(rnorm(80 * 12, mean = 1.8), ncol = 12),
    matrix(rnorm(80 * 12, mean = -1.8), ncol = 12)
  )
  rng_before <- .Random.seed
  crv <- compute_amd_curve(
    X, its = 2L, nin = 2L, nsp = 5L, seeds = 1:8,
    m = "adaptive", iter_max = 300L, verbose = FALSE
  )
  expect_identical(.Random.seed, rng_before)
  expect_s3_class(crv, "amd_curve")
  expect_identical(crv$settings$m_mode, "adaptive")
  expect_true(is.list(crv$settings$adaptive_spectrum))
  expect_true(crv$settings$m > 1.0 && crv$settings$m < 2.0)
  expect_identical(crv$c_peak, 3L)
})

test_that("compute_canonical_m2_curve_streaming reproduces 3-cluster peak and preserves RNG", {
  set.seed(505L)
  X <- rbind(
    matrix(rnorm(500 * 4, mean = -3.5), ncol = 4),
    matrix(rnorm(500 * 4, mean = 0.0), ncol = 4),
    matrix(rnorm(500 * 4, mean = 3.5), ncol = 4)
  )
  rng_before <- .Random.seed
  m2_c <- compute_canonical_m2_curve_streaming(
    X, c_values = 2:5, coreset_size = 400L, n_starts = 4L, seed = 2026L
  )
  expect_identical(.Random.seed, rng_before)
  expect_identical(names(m2_c), as.character(2:5))
  expect_true(all(m2_c >= 0 & m2_c <= 1))
  expect_identical(names(m2_c)[[which.max(m2_c)]], "3")
})

test_that("Mondrian Ordinal Hulls guarantee 100% integer contiguity and contain median", {
  p_ens <- c(0.01, 0.04, 0.40, 0.10, 0.02, 0.38, rep(0.005, 10L))
  p_ens <- p_ens / sum(p_ens)
  bands <- c("B1_K1", "B2_K2_3", "B3_K4_6", "B4_K7_9", "B5_K10_16")
  q_list <- list(
    aps_mondrian_q90 = stats::setNames(rep(0.85, 5L), bands),
    aps_mondrian_q95 = stats::setNames(rep(0.93, 5L), bands),
    mondrian_ordinal_q90 = stats::setNames(rep(0.45, 5L), bands),
    mondrian_ordinal_q95 = stats::setNames(rep(0.48, 5L), bands),
    global_ordinal_q90 = 0.45,
    global_ordinal_q95 = 0.48
  )
  cs <- AMDconfigurations:::.amd_v43_reconstruct_conformal_sets(p_ens, q_list)
  h90 <- cs$primary_conformal_interval_90
  h95 <- cs$primary_conformal_interval_95
  expect_identical(h90, seq.int(min(h90), max(h90)))
  expect_identical(h95, seq.int(min(h95), max(h95)))
  expect_true(all(h90 %in% h95))
})

test_that("pure-R v4.3.0 bundle contract loads, predicts, prints, summarizes, and plots", {
  skip_if_not_installed("digest")
  c_max <- 16L
  n_all <- 64L
  bands <- c("B1_K1", "B2_K2_3", "B3_K4_6", "B4_K7_9", "B5_K10_16")
  mnames <- c("mcfadden_listwise", "hgb_trees", "extra_trees", "random_forest", "mlp_smooth")

  stub_forest <- list(
    n_trees = 2L,
    roots = c(1L, 2L),
    feature = c(1L, 6L),
    threshold = c(0.5, 0.2),
    left = c(-1L, -3L),
    right = c(-2L, -4L),
    leaf_prob = c(0.25, 0.75, 0.30, 0.70)
  )
  stub_hgb <- list(
    n_trees = 1L,
    baseline = -0.5,
    roots = 1L,
    is_leaf = c(FALSE, TRUE, TRUE),
    feature = c(11L, 1L, 1L),
    threshold = c(0.05, 0.0, 0.0),
    missing_left = c(TRUE, TRUE, TRUE),
    left = c(2L, 0L, 0L),
    right = c(3L, 0L, 0L),
    value = c(0.0, -0.4, 0.8)
  )
  mock_bundle <- list(
    schema = "amd_predictor_bundle_v430",
    feature_contract = "amd_v43_invariant_trajectory_54_plus_10",
    amd_package_version = "0.5.0",
    created_utc = "2026-12-14T00:00:00Z",
    source_python_code_hash = "59236b2b5a3d2f9b",
    extractor_config_hash = "44fdb446fa788b82",
    source_pickle_sha256 = paste(rep("a", 64L), collapse = ""),
    extractor_cfg = local({
      cfg <- AMDconfigurations:::.amd_v43_default_extractor_config()
      cfg$n_starts_main <- 2L
      cfg$max_iter_main <- 40L
      cfg$n_starts_null <- 2L
      cfg$max_iter_null <- 30L
      cfg$n_null_draws <- 3L
      cfg$refine_iters <- 2L
      cfg
    }),
    raw_feature_names = AMDconfigurations:::.amd_v43_feature_names,
    augmented_context_names = AMDconfigurations:::.amd_v43_augmented_context_names,
    all_feature_names = c(
      AMDconfigurations:::.amd_v43_feature_names,
      AMDconfigurations:::.amd_v43_augmented_context_names
    ),
    model_names = mnames,
    temperatures = stats::setNames(rep(1.0, 5L), mnames),
    ensemble_weights = stats::setNames(rep(0.2, 5L), mnames),
    models = list(
      mcfadden_listwise = list(center = rep(0.0, n_all), scale = rep(1.0, n_all), beta = rep(0.05, n_all)),
      hgb_trees = stub_hgb,
      extra_trees = stub_forest,
      random_forest = stub_forest,
      mlp_smooth = list(
        center = rep(0.0, n_all), scale = rep(1.0, n_all),
        W1 = matrix(0.01, n_all, 4L), b1 = rep(0.0, 4L),
        W2 = matrix(0.01, 4L, 3L), b2 = rep(0.0, 3L),
        W3 = matrix(0.02, 3L, 1L), b3 = 0.0
      )
    ),
    ood = list(
      center = rep(0.0, 14L),
      scale = rep(1.0, 14L),
      cov_inv = diag(1.0, 14L),
      ref_z = matrix(0.0, nrow = 12L, ncol = 14L),
      calA_scores_sorted = seq(0.5, 6.0, length.out = 20L)
    ),
    cal_several = list(coef = c(1.0, -0.2, -0.1), intercept = 0.0),
    cal_exact_k = list(coef = c(0.8, 0.3, -0.2, -0.1, 0.2, 0.2), intercept = -0.2, n_features = 6L),
    conformal_quantiles = list(
      mondrian_ordinal_q90 = stats::setNames(rep(0.42, 5L), bands),
      mondrian_ordinal_q95 = stats::setNames(rep(0.47, 5L), bands),
      aps_mondrian_q90 = stats::setNames(rep(0.88, 5L), bands),
      aps_mondrian_q95 = stats::setNames(rep(0.94, 5L), bands),
      global_ordinal_q90 = 0.43,
      global_ordinal_q95 = 0.47
    ),
    contract = list(
      resolved_target = "operational_filtered_density_mode_count",
      n_campaign_range = c(45L, 75000L),
      d_campaign_range = c(2L, 200L)
    )
  )

  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(mock_bundle, tf)
  sha <- digest::digest(file = tf, algo = "sha256")

  loaded <- load_amd_predictor(tf, sha256 = sha)
  expect_s3_class(loaded, "amd_predictor_v430")
  expect_s3_class(loaded, "amd_predictor")

  set.seed(707L)
  X <- rbind(
    matrix(rnorm(60 * 6, mean = -3), ncol = 6),
    matrix(rnorm(60 * 6, mean = 3), ncol = 6)
  )
  rng_before <- .Random.seed
  pred <- predict_amd(X, loaded, seed = 2026L, verbose = FALSE)
  expect_identical(.Random.seed, rng_before)
  expect_s3_class(pred, "amd_prediction")
  expect_identical(pred$reader_generation, "v4.3.0")
  expect_true(pred$proposed_k %in% 1:16)
  h90 <- pred$primary_conformal_interval_90
  expect_identical(h90, seq.int(min(h90), max(h90)))
  expect_true(all(is.na(unlist(pred$reliability[c("one_several", "structure", "exact_k")]))))
  expect_output(print(pred), "Mondrian Ordinal Hull")
  s_obj <- summary(pred)
  expect_identical(s_obj$reader_generation, "v4.3.0")

  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({ grDevices::dev.off(); unlink(pf) }, add = TRUE)
  expect_identical(plot(pred), pred)
})
