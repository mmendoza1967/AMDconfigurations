# Pure-R Native Inference Engine for AMD Reader v4.3.0 -------------------------
# Evaluates the frozen 5-family ensemble (McFadden Conditional Logit, HGB,
# ExtraTrees, RandomForest, MLP), OOD conformal novelty p-values, separate
# calibrated one/several and exact-K certainties, and Band-Conditional Mondrian
# Ordinal Hulls I_M^{1-alpha}(X) with 0 external Python/reticulate dependencies.

.amd_v43_feature_names <- c(
  "is_c1",
  "c1_deficit_max_exc",
  "c1_deficit_max_bulk_exc",
  "c1_no_early_valley",
  "c1_no_early_fcma_valley",
  "amd_mstar",
  "amd_bal",
  "amd_min",
  "gap2",
  "sharpness_entropy",
  "amd_excess",
  "amd_bulk_excess",
  "amd_mc_evidence",
  "amd_z_pooled",
  "amd_bal_excess",
  "gap_disp",
  "exc_gain_left",
  "exc_drop_right",
  "exc_curvature",
  "bulk_exc_gain_left",
  "bulk_exc_drop_right",
  "bal_exc_gain_left",
  "bal_exc_drop_right",
  "disp_elbow_curv",
  "rel_to_max_exc",
  "global_max_exc",
  "global_max_bulk_exc",
  "global_max_mc_ev",
  "offset_from_peak_exc",
  "ari_cross",
  "nmi_cross",
  "soft_sim_cross",
  "min_jaccard_cross",
  "ari_drop_next",
  "jaccard_drop_next",
  "restart_consensus",
  "v_min_fisher",
  "v_med_fisher",
  "v_min_bridge2d",
  "v_med_bridge2d",
  "v_joint_min",
  "v_fisher_drop_next",
  "v_bridge2d_drop_next",
  "fcma_amd_bal",
  "fcma_v_min_fisher",
  "fcma_vf_drop_next",
  "ari_adj_prev",
  "ari_adj_next",
  "min_soft_mass_scaled",
  "min_hard_mass_scaled",
  "has_ghost_cluster",
  "unidentifiable_c",
  "bulk_to_total_dim_ratio",
  "degeneracy_log_premium"
)

.amd_v43_augmented_context_names <- c(
  "max_valley_across_curve",
  "max_fcma_valley_across_curve",
  "max_ari_across_curve",
  "diff_from_best_composite",
  "offset_from_best_valley_c",
  "max_higher_valid_valley",
  "max_higher_fcma_valley",
  "max_higher_jaccard_valley",
  "max_higher_bal_excess",
  "frac_higher_strong_resolutions"
)

.amd_v43_mondrian_bands <- list(
  B1_K1     = c(1L, 1L),
  B2_K2_3   = c(2L, 3L),
  B3_K4_6   = c(4L, 6L),
  B4_K7_9   = c(7L, 9L),
  B5_K10_16 = c(10L, 16L)
)

.amd_v43_k_to_band <- function(k) {
  k <- as.integer(k)
  out <- rep("B5_K10_16", length(k))
  out[k == 1L] <- "B1_K1"
  out[k >= 2L & k <= 3L] <- "B2_K2_3"
  out[k >= 4L & k <= 6L] <- "B3_K4_6"
  out[k >= 7L & k <= 9L] <- "B4_K7_9"
  out
}

.amd_v43_np_std0 <- function(x) {
  m <- mean(x)
  sqrt(mean((x - m)^2))
}

.amd_v43_logsumexp <- function(x) {
  mx <- max(x)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(x - mx)))
}

.amd_v43_clip <- function(x, lo, hi) {
  pmin(pmax(x, lo), hi)
}

.amd_v43_round_float32 <- function(X) {
  dims <- dim(X)
  raw_f32 <- writeBin(as.double(X), raw(), size = 4L, endian = "little")
  vals <- readBin(raw_f32, "double", n = length(X), size = 4L, endian = "little")
  if (!is.null(dims)) dim(vals) <- dims
  vals
}

.amd_v43_validate_bundle <- function(bundle) {
  if (!is.list(bundle) || !identical(bundle$schema, "amd_predictor_bundle_v430")) {
    stop("bundle is not a valid amd_predictor_bundle_v430 object.", call. = FALSE)
  }
  req <- c(
    "schema", "feature_contract", "amd_package_version", "created_utc",
    "source_python_code_hash", "extractor_config_hash", "source_pickle_sha256",
    "extractor_cfg", "raw_feature_names", "augmented_context_names",
    "all_feature_names", "model_names", "temperatures", "ensemble_weights",
    "models", "ood", "cal_several", "cal_exact_k", "conformal_quantiles", "contract"
  )
  miss <- setdiff(req, names(bundle))
  if (length(miss) > 0L) {
    stop("v4.3.0 bundle lacks required fields: ", paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  if (!identical(as.character(bundle$raw_feature_names), .amd_v43_feature_names) ||
      !identical(as.character(bundle$augmented_context_names), .amd_v43_augmented_context_names) ||
      length(bundle$all_feature_names) != 64L) {
    stop("v4.3.0 bundle feature names do not match the 54+10=64 invariant contract.", call. = FALSE)
  }
  expected_models <- c("mcfadden_listwise", "hgb_trees", "extra_trees", "random_forest", "mlp_smooth")
  if (!identical(as.character(bundle$model_names), expected_models) ||
      !all(expected_models %in% names(bundle$models))) {
    stop("v4.3.0 bundle does not contain all five required model families.", call. = FALSE)
  }
  invisible(TRUE)
}

.amd_v43_augment_features <- function(feat_mat) {
  c_max <- nrow(feat_mat)
  idx <- function(nm) match(nm, .amd_v43_feature_names)

  i_c1_nov  <- idx("c1_no_early_valley")
  i_c1_nofv <- idx("c1_no_early_fcma_valley")
  i_amd_exc <- idx("amd_excess")
  i_blk_exc <- idx("amd_bulk_excess")
  i_bal_exc <- idx("amd_bal_excess")
  i_ari     <- idx("ari_cross")
  i_jacc    <- idx("min_jaccard_cross")
  i_vjoint  <- idx("v_joint_min")
  i_fcma_vf <- idx("fcma_v_min_fisher")
  i_ghost   <- idx("has_ghost_cluster")
  i_unid    <- idx("unidentifiable_c")
  i_gmax_ex <- idx("global_max_exc")

  sub <- feat_mat[2:c_max, , drop = FALSE]
  n_sub <- nrow(sub)
  viable <- (1.0 - sub[, i_ghost]) * (1.0 - sub[, i_unid])
  valid_valley <- sub[, i_vjoint] * viable
  fcma_valley <- sub[, i_fcma_vf] * (1.0 - sub[, i_unid])
  best_pair_v <- pmax(valid_valley, 0.85 * fcma_valley)
  jacc_valley <- sub[, i_jacc] * valid_valley
  bal_exc_ng <- sub[, i_bal_exc] * viable
  strong_flag <- as.double((best_pair_v > 0.25) & ((sub[, i_jacc] > 0.50) | (fcma_valley > 0.45)))

  max_val <- max(valid_valley)
  max_fcma_val <- max(fcma_valley)
  max_ari <- max(sub[, i_ari] * viable)
  best_val_c <- 1L + which.max(best_pair_v)

  comp <- numeric(c_max)
  comp[1L] <- 0.5 * (feat_mat[1L, i_c1_nov] + feat_mat[1L, i_c1_nofv]) - max(0.0, feat_mat[1L, i_gmax_ex])
  comp[2:c_max] <- (
    0.20 * sub[, i_amd_exc] +
    0.15 * sub[, i_blk_exc] +
    0.30 * sub[, i_jacc] * viable +
    0.35 * best_pair_v
  )
  best_comp <- max(comp)

  extra <- matrix(0.0, nrow = c_max, ncol = length(.amd_v43_augmented_context_names))
  for (r_i in seq_len(c_max)) {
    c_val <- r_i
    # Python 0-based r = r_i - 1; sub_after_start = max(0, r) -> 1-based index into sub is max(1L, r_i)
    sub_start <- if (r_i == 1L) 1L else (r_i - 0L)
    if (r_i == 1L) {
      idx_hi <- seq_len(n_sub)
    } else if ((r_i - 0L) <= n_sub) {
      # Note: Python r = c_val - 1; sub has length c_max - 1 (indices 0..c_max-2 for c=2..c_max).
      # sub[sub_after_start:] with sub_after_start = max(0, r):
      # When r=0 (c=1): sub[0:] -> all c=2..16 (1..15 in 1-based).
      # When r=1 (c=2): sub[1:] -> c=3..16 (2..15 in 1-based).
      # When r=15 (c=16): sub_after_start=15 >= 15 -> empty!
      idx_hi <- r_i:n_sub
    } else {
      idx_hi <- integer(0L)
    }
    if (length(idx_hi) > 0L) {
      hi_vv <- max(valid_valley[idx_hi])
      hi_fv <- max(fcma_valley[idx_hi])
      hi_jv <- max(jacc_valley[idx_hi])
      hi_be <- max(bal_exc_ng[idx_hi])
      hi_fr <- sum(strong_flag[idx_hi]) / max(as.double(c_max - 1L), 1.0)
    } else {
      hi_vv <- 0.0; hi_fv <- 0.0; hi_jv <- 0.0; hi_be <- 0.0; hi_fr <- 0.0
    }
    extra[r_i, ] <- c(
      max_val,
      max_fcma_val,
      max_ari,
      comp[r_i] - best_comp,
      tanh((as.double(c_val) - as.double(best_val_c)) / 2.5),
      hi_vv,
      hi_fv,
      hi_jv,
      hi_be,
      hi_fr
    )
  }
  out <- cbind(feat_mat, extra)
  colnames(out) <- c(.amd_v43_feature_names, .amd_v43_augmented_context_names)
  out
}

.amd_v43_dataset_invariant_summary <- function(aug_mat) {
  idx <- function(nm) match(nm, .amd_v43_feature_names)
  c_max <- nrow(aug_mat)
  sub <- aug_mat[2:c_max, , drop = FALSE]
  viable <- (1.0 - sub[, idx("has_ghost_cluster")]) * (1.0 - sub[, idx("unidentifiable_c")])
  c(
    aug_mat[1L, idx("bulk_to_total_dim_ratio")],
    aug_mat[1L, idx("global_max_exc")],
    aug_mat[1L, idx("global_max_bulk_exc")],
    aug_mat[1L, idx("global_max_mc_ev")],
    aug_mat[1L, idx("c1_no_early_valley")],
    max(sub[, idx("amd_bal_excess")]),
    max(sub[, idx("ari_cross")] * viable),
    max(sub[, idx("min_jaccard_cross")] * viable),
    max(sub[, idx("v_min_fisher")] * viable),
    max(sub[, idx("v_min_bridge2d")] * viable),
    max(sub[, idx("fcma_v_min_fisher")] * (1.0 - sub[, idx("unidentifiable_c")])),
    mean(sub[, idx("has_ghost_cluster")]),
    .amd_v43_np_std0(sub[, idx("amd_excess")]),
    min(sub[, idx("ari_cross")])
  )
}

.amd_v43_eval_forest <- function(forest, X_f32) {
  n_r <- nrow(X_f32)
  n_t <- forest$n_trees
  cur <- rep(forest$roots, each = n_r)
  row_id <- rep.int(seq_len(n_r), times = n_t)
  feat <- forest$feature
  thr  <- forest$threshold
  lc   <- forest$left
  rc   <- forest$right

  act <- which(cur > 0L)
  while (length(act) > 0L) {
    nd <- cur[act]
    xv <- X_f32[row_id[act] + (feat[nd] - 1L) * n_r]
    go_l <- xv <= thr[nd]
    nxt <- rc[nd]
    nxt[go_l] <- lc[nd][go_l]
    cur[act] <- nxt
    act <- act[nxt > 0L]
  }
  probs_mat <- matrix(forest$leaf_prob[-cur], nrow = n_r, ncol = n_t)
  rowMeans(probs_mat)
}

.amd_v43_eval_hgb <- function(hgb, X_aug) {
  n_r <- nrow(X_aug)
  n_t <- hgb$n_trees
  cur <- rep(hgb$roots, each = n_r)
  row_id <- rep.int(seq_len(n_r), times = n_t)
  is_leaf <- hgb$is_leaf
  feat    <- hgb$feature
  thr     <- hgb$threshold
  miss_l  <- hgb$missing_left
  lc      <- hgb$left
  rc      <- hgb$right

  act <- which(!is_leaf[cur])
  while (length(act) > 0L) {
    nd <- cur[act]
    xv <- X_aug[row_id[act] + (feat[nd] - 1L) * n_r]
    na_m <- is.na(xv)
    go_l <- xv <= thr[nd]
    if (any(na_m)) go_l[na_m] <- miss_l[nd][na_m]
    nxt <- rc[nd]
    nxt[go_l] <- lc[nd][go_l]
    cur[act] <- nxt
    act <- act[!is_leaf[nxt]]
  }
  val_mat <- matrix(hgb$value[cur], nrow = n_r, ncol = n_t)
  raw_pred <- hgb$baseline + rowSums(val_mat)
  stats::plogis(raw_pred)
}

.amd_v43_raw_model_scores <- function(bundle, name, X_aug, X_f32 = NULL) {
  mdl <- bundle$models[[name]]
  if (identical(name, "mcfadden_listwise")) {
    Xs <- sweep(sweep(X_aug, 2L, mdl$center, "-"), 2L, mdl$scale, "/")
    Xs <- .amd_v43_clip(Xs, -8.0, 8.0)
    return(as.double(Xs %*% mdl$beta))
  }
  if (identical(name, "mlp_smooth")) {
    Xs <- sweep(sweep(X_aug, 2L, mdl$center, "-"), 2L, mdl$scale, "/")
    Xs <- .amd_v43_clip(Xs, -8.0, 8.0)
    H1 <- tanh(sweep(Xs %*% mdl$W1, 2L, mdl$b1, "+"))
    H2 <- tanh(sweep(H1 %*% mdl$W2, 2L, mdl$b2, "+"))
    z3 <- as.double(H2 %*% mdl$W3) + mdl$b3[[1L]]
    p <- .amd_v43_clip(stats::plogis(z3), 1e-6, 1.0 - 1e-6)
    return(stats::qlogis(p))
  }
  if (identical(name, "hgb_trees")) {
    p <- .amd_v43_clip(.amd_v43_eval_hgb(mdl, X_aug), 1e-6, 1.0 - 1e-6)
    return(stats::qlogis(p))
  }
  if (is.null(X_f32)) X_f32 <- .amd_v43_round_float32(X_aug)
  p <- .amd_v43_clip(.amd_v43_eval_forest(mdl, X_f32), 1e-6, 1.0 - 1e-6)
  stats::qlogis(p)
}

.amd_v43_js_divergence <- function(probs_mat) {
  # probs_mat: n_models x c_max
  P <- .amd_v43_clip(probs_mat, 1e-15, 1.0)
  P <- P / rowSums(P)
  M <- colMeans(P)
  log_M <- log(M)
  kl <- rowSums(P * sweep(log(P), 2L, log_M, "-"))
  .amd_v43_clip(mean(kl) / log(nrow(P)), 0.0, 1.0)
}

.amd_v43_ood_distance_and_pvalue <- function(ood, z_vec, epistemic_js) {
  zs <- (z_vec - ood$center) / ood$scale
  qform <- as.double(crossprod(zs, ood$cov_inv %*% zs))
  maha <- sqrt(max(0.0, qform / length(zs)))
  # dists = sqrt(rowMeans((ref_z - zs)^2))
  diff_mat <- sweep(ood$ref_z, 2L, zs, "-")
  dists <- sqrt(rowMeans(diff_mat * diff_mat))
  k_use <- min(10L, length(dists))
  knn_d <- mean(sort.int(dists, partial = seq_len(k_use))[seq_len(k_use)])
  ood_s <- 0.45 * maha + 0.45 * knn_d + 1.50 * epistemic_js
  cala <- ood$calA_scores_sorted
  if (is.null(cala) || length(cala) == 0L) {
    return(list(ood_score = ood_s, p_novelty = 0.5))
  }
  n_cal_a <- length(cala)
  n_ge <- sum(cala >= ood_s)
  p_nov <- as.double(1L + n_ge) / as.double(n_cal_a + 1L)
  list(ood_score = ood_s, p_novelty = p_nov)
}

.amd_v43_apply_ood_tempering <- function(p_raw, p_novelty) {
  p <- .amd_v43_clip(p_raw, 1e-12, 1.0)
  p <- p / sum(p)
  if (p_novelty < 0.05) {
    severity <- max(0.0, (0.05 - p_novelty) / 0.05)
    lam <- 0.35 * severity
    p <- (1.0 - lam) * p + lam * (1.0 / length(p))
    p <- p / sum(p)
  }
  p
}

.amd_v43_aps_nonconformity <- function(p_post) {
  ord <- order(-p_post, seq_along(p_post))
  scores <- numeric(length(p_post))
  cum <- 0.0
  for (idx_c in ord) {
    scores[idx_c] <- cum
    cum <- cum + p_post[idx_c]
  }
  scores
}

.amd_v43_ordinal_cdf_nonconformity <- function(p_post) {
  cdf <- cumsum(p_post)
  f_prev <- c(0.0, cdf[-length(cdf)])
  one_minus_f <- pmax(0.0, 1.0 - cdf)
  pmax(f_prev, one_minus_f)
}

.amd_v43_reconstruct_conformal_sets <- function(p_ens, quantiles) {
  c_max <- length(p_ens)
  ord <- order(-p_ens, seq_along(p_ens))
  k_hat <- ord[[1L]]
  cands <- seq_len(c_max)
  bands <- .amd_v43_k_to_band(cands)

  s_aps <- .amd_v43_aps_nonconformity(p_ens)
  aps_q90 <- unlist(quantiles$aps_mondrian_q90)[bands]
  aps_q95 <- unlist(quantiles$aps_mondrian_q95)[bands]
  cset_90 <- cands[(cands == k_hat) | (s_aps <= aps_q90 + 1e-12)]
  cset_95 <- cands[(cands == k_hat) | (s_aps <= aps_q95 + 1e-12)]

  s_ord <- .amd_v43_ordinal_cdf_nonconformity(p_ens)
  k_med <- which.min(s_ord)
  g_ord_q90 <- as.double(quantiles$global_ordinal_q90)
  g_ord_q95 <- as.double(quantiles$global_ordinal_q95)
  ord_90 <- cands[(cands == k_med) | (s_ord <= g_ord_q90 + 1e-12)]
  ord_95 <- cands[(cands == k_med) | (s_ord <= g_ord_q95 + 1e-12)]

  m_ord_q90 <- unlist(quantiles$mondrian_ordinal_q90)[bands]
  m_ord_q95 <- unlist(quantiles$mondrian_ordinal_q95)[bands]
  cm_90 <- cands[(cands == k_med) | (s_ord <= m_ord_q90 + 1e-12)]
  cm_95 <- cands[(cands == k_med) | (s_ord <= m_ord_q95 + 1e-12)]
  hull_90 <- seq.int(min(cm_90), max(cm_90))
  hull_95 <- seq.int(min(cm_95), max(cm_95))

  list(
    primary_conformal_interval_90 = as.integer(hull_90),
    primary_conformal_interval_95 = as.integer(hull_95),
    conformal_interval_90_mondrian_ordinal = as.integer(hull_90),
    conformal_interval_95_mondrian_ordinal = as.integer(hull_95),
    conformal_set_90 = as.integer(cset_90),
    conformal_set_95 = as.integer(cset_95),
    conformal_interval_90_global_ordinal = as.integer(ord_90),
    conformal_interval_95_global_ordinal = as.integer(ord_95)
  )
}

.amd_v43_predict_from_features <- function(bundle, feat_mat, n_obs = NULL) {
  .amd_v43_validate_bundle(bundle)
  if (is.list(feat_mat) && !is.data.frame(feat_mat) && !is.null(feat_mat$features)) {
    if (is.null(n_obs) && !is.null(feat_mat$curve$n)) {
      n_obs <- as.integer(feat_mat$curve$n)
    }
    feat_mat <- feat_mat$features
  }
  feat_mat <- as.matrix(feat_mat)
  storage.mode(feat_mat) <- "double"
  c_max <- as.integer(bundle$extractor_cfg$c_max)
  if (nrow(feat_mat) != c_max || ncol(feat_mat) != 54L) {
    stop(sprintf("Expected (%d, 54) candidate feature matrix, got (%d, %d).",
                 c_max, nrow(feat_mat), ncol(feat_mat)), call. = FALSE)
  }

  aug <- .amd_v43_augment_features(feat_mat)
  X_f32 <- .amd_v43_round_float32(aug)
  mnames <- as.character(bundle$model_names)

  pm_mat <- matrix(0.0, nrow = length(mnames), ncol = c_max,
                   dimnames = list(mnames, as.character(seq_len(c_max))))
  for (i in seq_along(mnames)) {
    nm <- mnames[[i]]
    tau <- as.double(bundle$temperatures[[nm]])
    ts <- tau * .amd_v43_raw_model_scores(bundle, nm, aug, X_f32 = X_f32)
    pm_mat[i, ] <- exp(ts - .amd_v43_logsumexp(ts))
  }

  js_div <- .amd_v43_js_divergence(pm_mat)
  z_vec <- .amd_v43_dataset_invariant_summary(aug)
  ood_res <- .amd_v43_ood_distance_and_pvalue(bundle$ood, z_vec, js_div)
  ood_s <- ood_res$ood_score
  p_nov <- ood_res$p_novelty

  app_tier <- if (p_nov >= 0.05) {
    "in_domain"
  } else if (p_nov >= 0.01) {
    "borderline"
  } else {
    "out_of_domain"
  }

  w_ens <- as.double(bundle$ensemble_weights[mnames])
  p_raw <- as.double(crossprod(w_ens, pm_mat))
  p_ens <- .amd_v43_apply_ood_tempering(p_raw, p_nov)

  ord <- order(-p_ens, seq_along(p_ens))
  k_hat <- as.integer(ord[[1L]])
  p_top1 <- .amd_v43_clip(p_ens[[ord[[1L]]]], 1e-6, 1.0 - 1e-6)
  p_top2 <- max(p_ens[[ord[[2L]]]], 1e-6)
  nov_pen <- -log(max(p_nov, 1e-4))

  # Separate calibrated one-vs-several certainty
  p_sev_raw <- .amd_v43_clip(1.0 - p_ens[[1L]], 1e-6, 1.0 - 1e-6)
  x_sev <- c(stats::qlogis(p_sev_raw), js_div, nov_pen)
  p_several <- stats::plogis(sum(bundle$cal_several$coef * x_sev) + bundle$cal_several$intercept)
  if (p_nov < 0.05) {
    p_several <- 0.5 + (p_several - 0.5) * (p_nov / 0.05)
  }
  several_call <- if (p_several >= 0.5) "several_modes" else "single_mode"
  one_vs_several_cert <- if (identical(several_call, "several_modes")) p_several else (1.0 - p_several)

  # Separate calibrated exact-K certainty
  idx_fn <- function(nm) match(nm, .amd_v43_feature_names)
  sub <- aug[2:c_max, , drop = FALSE]
  viable <- (1.0 - sub[, idx_fn("has_ghost_cluster")]) * (1.0 - sub[, idx_fn("unidentifiable_c")])
  obs_max_v <- max(pmax(
    sub[, idx_fn("v_joint_min")] * viable,
    0.85 * sub[, idx_fn("fcma_v_min_fisher")] * (1.0 - sub[, idx_fn("unidentifiable_c")])
  ))
  obs_gmax_exc <- aug[1L, idx_fn("global_max_exc")]
  row_exk <- c(stats::qlogis(p_top1), log(p_top1 / p_top2), js_div, nov_pen, obs_max_v, obs_gmax_exc)
  row_exk <- row_exk[seq_len(bundle$cal_exact_k$n_features)]
  exact_k_cert <- stats::plogis(sum(bundle$cal_exact_k$coef * row_exk) + bundle$cal_exact_k$intercept)
  if (p_nov < 0.05) {
    exact_k_cert <- exact_k_cert * (p_nov / 0.05)
  }

  small_n_caution <- isTRUE(!is.null(n_obs) && is.finite(n_obs) && n_obs < 150L && k_hat > 1L && obs_gmax_exc < 0.08)
  if (small_n_caution && identical(app_tier, "in_domain")) {
    app_tier <- "borderline"
  }

  csets <- .amd_v43_reconstruct_conformal_sets(p_ens, bundle$conformal_quantiles)
  family_top_k <- stats::setNames(apply(pm_mat, 1L, which.max), mnames)
  p_nov_rounded <- round(p_nov, 4L)

  list(
    k_hat = k_hat,
    posterior_array = stats::setNames(p_ens, as.character(seq_len(c_max))),
    top2_candidates = as.integer(ord[1:2]),
    exact_k_certainty = .amd_v43_clip(exact_k_cert, 0.0, 1.0),
    one_vs_several_call = several_call,
    p_several_modes = .amd_v43_clip(p_several, 0.0, 1.0),
    raw_p_several_modes = .amd_v43_clip(1.0 - p_ens[[1L]], 0.0, 1.0),
    one_vs_several_certainty = .amd_v43_clip(one_vs_several_cert, 0.0, 1.0),
    primary_conformal_interval_90 = csets$primary_conformal_interval_90,
    primary_conformal_interval_95 = csets$primary_conformal_interval_95,
    conformal_interval_90_mondrian_ordinal = csets$conformal_interval_90_mondrian_ordinal,
    conformal_interval_95_mondrian_ordinal = csets$conformal_interval_95_mondrian_ordinal,
    conformal_set_90 = csets$conformal_set_90,
    conformal_set_95 = csets$conformal_set_95,
    conformal_interval_90_global_ordinal = csets$conformal_interval_90_global_ordinal,
    conformal_interval_95_global_ordinal = csets$conformal_interval_95_global_ordinal,
    applicability_tier = app_tier,
    small_sample_anisotropy_caution = small_n_caution,
    ood_novelty_pvalue = p_nov_rounded,
    p_novelty_exact = p_nov,
    novelty_in_domain_p_ge_005 = isTRUE(p_nov_rounded >= 0.05),
    ood_score = ood_s,
    epistemic_js_divergence = js_div,
    family_top_k = family_top_k,
    per_family_posteriors = pm_mat
  )
}
