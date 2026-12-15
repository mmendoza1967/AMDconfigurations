test_that("identify_vi_amd confirms multimodal signal and abstains on unimodal nulls in continuous and count regimes", {
  skip_on_cran()
  # 1. Continuous positive: 240 x 40 with 8 strongly trimodal columns + 32 heavy-tailed noise columns
  set.seed(20260801L)
  n <- 240L
  p <- 40L
  X_cont <- matrix(rt(n * p, df = 5), nrow = n, ncol = p)
  grp <- sample.int(3L, size = n, replace = TRUE)
  shifts <- rbind(rep(-4.0, 8L), rep(0.0, 8L), rep(4.0, 8L))
  X_cont[, 1:8] <- matrix(rnorm(n * 8L, sd = 0.65), nrow = n, ncol = 8L) + shifts[grp, ]
  colnames(X_cont) <- paste0("Feat_", seq_len(p))

  rng_before <- .Random.seed
  res_pos <- identify_vi_amd(X_cont, case_id = "unit_cont_pos", max_directions = 3L)
  expect_identical(.Random.seed, rng_before)
  expect_s3_class(res_pos, "amd_vi_verification")
  expect_identical(res_pos$regime, "continuous")
  expect_true(res_pos$signal_supported)
  expect_identical(res_pos$status, "E_CONFIRMED")
  expect_true(sum(res_pos$selected_indices %in% 1:8) >= 6L)
  expect_false(res_pos$estimand_boundaries$modal_count_claim)
  expect_output(print(res_pos), "VI-UNIFIED-2.1.0")
  expect_output(print(summary(res_pos)), "Summary of VI-UNIFIED-2.1.0")

  # 2. Continuous unimodal factor null: 240 x 35 single-factor Gaussian -> must abstain!
  z1 <- rnorm(n)
  load1 <- c(rep(1.6, 12L), rep(0.0, 23L))
  X_null <- outer(z1, load1) + matrix(rnorm(n * 35L), nrow = n, ncol = 35L)
  res_null <- identify_vi_amd(X_null, case_id = "unit_cont_null", max_directions = 2L)
  expect_false(res_null$signal_supported)
  expect_length(res_null$selected_indices, 0L)
  expect_null(res_null$X_selected_amd)

  # 3. Discrete count multimodal positive with variable cell exposure
  exp_i <- exp(rnorm(n, mean = 0.0, sd = 0.45))
  rates <- matrix(1.5, nrow = n, ncol = 36L)
  g_cnt <- sample.int(2L, size = n, replace = TRUE)
  rates[g_cnt == 1L, 1:8] <- 0.35
  rates[g_cnt == 2L, 1:8] <- 6.50
  Y_cnt <- matrix(rpois(n * 36L, lambda = rates * exp_i), nrow = n, ncol = 36L)
  res_cnt <- identify_vi_amd(Y_cnt, case_id = "unit_cnt_pos", exposure = exp_i, max_directions = 2L)
  expect_identical(res_cnt$regime, "count")
  expect_true(res_cnt$variable_exposure)
  expect_true(res_cnt$signal_supported)
  expect_true(sum(res_cnt$selected_indices %in% 1:8) >= 6L)
  expect_identical(dim(res_cnt$X_selected_amd), c(n, length(res_cnt$selected_indices)))
})

test_that("identify_vi_amd validates dimensional and split contracts and fast continuous D->V->E smoke check", {
  expect_error(identify_vi_amd(matrix(0, 50L, 10L)), "at least 120 rows")
  expect_error(identify_vi_amd(matrix(0, 150L, 5L)), "8 columns")
  expect_error(
    identify_vi_amd(matrix(rnorm(150L * 10L), 150L, 10L), split_sizes = c(30L, 60L, 60L)),
    "each >= 40"
  )

  # Non-collinear 2D triangle of 3 well-separated clusters (cannot be absorbed by 1D curved-t null on any BLAS)
  set.seed(20260801L)
  n_fast <- 210L
  p_fast <- 16L
  X_fast <- matrix(rnorm(n_fast * p_fast), nrow = n_fast, ncol = p_fast)
  g_fast <- rep(1:3, length.out = n_fast)
  sh <- rbind(
    c(rep(-5.5, 4L), rep(-3.0, 4L)),
    c(rep( 5.5, 4L), rep(-3.0, 4L)),
    c(rep( 0.0, 4L), rep( 6.0, 4L))
  )
  X_fast[, 1:8] <- matrix(rnorm(n_fast * 8L, sd = 0.45), nrow = n_fast, ncol = 8L) + sh[g_fast, ]
  rng_before <- .Random.seed
  res_fast <- identify_vi_amd(X_fast, case_id = "cran_fast_cont", max_directions = 1L)
  expect_identical(.Random.seed, rng_before)
  expect_s3_class(res_fast, "amd_vi_verification")
  expect_identical(res_fast$regime, "continuous")
  expect_true(res_fast$signal_supported)
  expect_identical(res_fast$status, "E_CONFIRMED")
  expect_output(print(res_fast), "VI-UNIFIED-2.1.0")
  expect_output(print(summary(res_fast)), "Summary of VI-UNIFIED-2.1.0")
})
