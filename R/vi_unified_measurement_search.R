# Pure-R Native VI-UNIFIED-2.1.0: Measurement Regime Detection, Stage-1 Multi-Axis
# Modal Subspace Search, Simplex Pairing, and Internal D-Only Cross-Fitted Pruning.
# Zero external dependencies beyond base R (stats).

.vi_kmeans_pp <- function(X, k, n_init = 6L, max_iter = 35L, seed = 101L) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  n <- nrow(X)
  p <- ncol(X)
  if (k <= 1L || n <= 1L) return(rep(1L, n))
  k_eff <- min(as.integer(k), n)
  x_norm2 <- rowSums(X * X)

  .amd_with_seed(as.integer(seed %% 2147483647), {
    best_inertia <- Inf
    best_labels <- rep(1L, n)

    for (init_i in seq_len(max(as.integer(n_init), 1L))) {
      centers <- matrix(0.0, nrow = k_eff, ncol = p)
      first <- sample.int(n, size = 1L)
      centers[1L, ] <- X[first, ]
      min_d2 <- pmax(x_norm2 + sum(centers[1L, ]^2) - 2.0 * as.double(X %*% centers[1L, ]), 0.0)

      if (k_eff >= 2L) {
        for (c_idx in 2:k_eff) {
          tot <- sum(min_d2)
          pick <- if (tot <= 1e-18) sample.int(n, size = 1L) else sample.int(n, size = 1L, prob = min_d2 / tot)
          centers[c_idx, ] <- X[pick, ]
          d2_new <- pmax(x_norm2 + sum(centers[c_idx, ]^2) - 2.0 * as.double(X %*% centers[c_idx, ]), 0.0)
          min_d2 <- pmin(min_d2, d2_new)
        }
      }

      labels <- rep(1L, n)
      for (it in seq_len(max_iter)) {
        c_norm2 <- rowSums(centers * centers)
        dist2 <- pmax(outer(x_norm2, c_norm2, "+") - 2.0 * tcrossprod(X, centers), 0.0)
        new_labels <- max.col(-dist2, ties.method = "first")
        if (identical(new_labels, labels) && it > 1L) break
        labels <- new_labels
        for (j in seq_len(k_eff)) {
          mj <- which(labels == j)
          if (length(mj) > 0L) {
            centers[j, ] <- colMeans(X[mj, , drop = FALSE])
          } else {
            far <- which.max(apply(dist2, 1L, min))
            centers[j, ] <- X[far, ]
          }
        }
      }
      c_norm2 <- rowSums(centers * centers)
      dist2 <- pmax(outer(x_norm2, c_norm2, "+") - 2.0 * tcrossprod(X, centers), 0.0)
      labels <- max.col(-dist2, ties.method = "first")
      inertia <- sum(dist2[seq_len(n) + (labels - 1L) * n])
      if (inertia < best_inertia) {
        best_inertia <- inertia
        best_labels <- labels
      }
    }
    best_labels
  })
}

.vi_fit_D_quanta_rule <- function(X_D, min_pos_entries = 5L) {
  n_D <- nrow(X_D)
  min_pos_entries <- max(2L, as.integer(min_pos_entries))
  if (any(!is.finite(X_D)) || any(X_D < -1e-9)) {
    return(list(is_count = FALSE, mode = "continuous", q_global = NULL, med_delta = NULL))
  }
  sample_idx <- unique(as.integer(round(seq(1, n_D, length.out = min(n_D, 64L)))))
  sub_sample <- X_D[sample_idx, , drop = FALSE]
  if (any(X_D > 1e-12) && max(abs(sub_sample - round(sub_sample))) <= 1e-5) {
    if (max(abs(X_D - round(X_D))) <= 1e-5) {
      return(list(is_count = TRUE, mode = "unit_integer", q_global = 1.0, med_delta = 1.0))
    }
  }

  q_pct <- function(v, pr) as.double(stats::quantile(v, probs = pr, names = FALSE, type = 7))
  err_stat <- function(v, n_v, pr, tol) {
    if (n_v < 5L) (max(v) < tol) else (q_pct(v, pr) < tol)
  }

  scan_indices <- function(idx_vec, div_max = 5L, tol1 = 2.5e-3, rtol1 = 5e-4, tol2 = 2e-3) {
    v_ok <- 0L
    elig <- 0L
    deltas <- numeric(0L)
    for (i in idx_vec) {
      row_i <- X_D[i, ]
      vals <- row_i[row_i > 1e-12]
      nv <- length(vals)
      if (nv < min_pos_entries) next
      elig <- elig + 1L
      vmin <- min(vals)
      found_q <- NA_real_
      for (div in seq_len(div_max)) {
        q <- vmin / div
        ratios <- vals / q
        rounded <- pmax(round(ratios), 1.0)
        abs_err <- abs(ratios - rounded)
        rel_err <- abs_err / rounded
        if (err_stat(abs_err, nv, 0.98, tol1) && max(rel_err) < rtol1) {
          q_ref <- sum(vals) / sum(rounded)
          ratios2 <- vals / q_ref
          rounded2 <- pmax(round(ratios2), 1.0)
          if (err_stat(abs(ratios2 - rounded2), nv, 0.99, tol2)) {
            found_q <- q_ref
            break
          }
        }
      }
      if (!is.na(found_q)) {
        v_ok <- v_ok + 1L
        deltas <- c(deltas, found_q)
      }
    }
    list(valid = v_ok, eligible = elig, deltas = deltas)
  }

  sc1 <- scan_indices(sample_idx, div_max = if (min_pos_entries < 5L) 5L else 4L,
                      tol1 = 2.5e-3, rtol1 = 5e-4, tol2 = 2e-3)
  if (sc1$eligible == 0L && n_D > length(sample_idx)) {
    sc1 <- scan_indices(seq_len(n_D), div_max = 5L, tol1 = 2.5e-3, rtol1 = 5e-4, tol2 = 2e-3)
  }
  if (sc1$eligible == 0L || sc1$valid < 0.90 * sc1$eligible) {
    return(list(is_count = FALSE, mode = "continuous", q_global = NULL, med_delta = NULL))
  }

  sampled_deltas <- sc1$deltas
  med_delta <- stats::median(sampled_deltas)
  if (max(abs(sampled_deltas - med_delta)) / max(med_delta, 1e-30) < 1e-4) {
    pos_vals <- sub_sample[sub_sample > 1e-12]
    if (length(pos_vals) == 0L) pos_vals <- X_D[X_D > 1e-12]
    q_global <- sum(pos_vals) / sum(pmax(round(pos_vals / med_delta), 1.0))
    chk_idx <- unique(as.integer(round(seq(1, n_D, length.out = min(n_D, 128L)))))
    ratios_chk <- X_D[chk_idx, , drop = FALSE] / q_global
    if (max(abs(ratios_chk - round(ratios_chk))) < 2.5e-3) {
      return(list(is_count = TRUE, mode = "global_quantum", q_global = q_global, med_delta = med_delta))
    }
  }

  sc_all <- scan_indices(seq_len(n_D), div_max = 5L, tol1 = 3e-3, rtol1 = 8e-4, tol2 = 2.5e-3)
  if (sc_all$eligible > 0L && sc_all$valid >= 0.90 * sc_all$eligible) {
    return(list(is_count = TRUE, mode = "row_quanta", q_global = NULL, med_delta = med_delta))
  }
  list(is_count = FALSE, mode = "continuous", q_global = NULL, med_delta = NULL)
}

.vi_recover_single_row_quantum <- function(row_vec, med_delta_fallback) {
  if (any(!is.finite(row_vec)) || any(row_vec < -1e-9)) {
    return(list(q = med_delta_fallback, compatible = FALSE, sparse_single = FALSE))
  }
  vals <- row_vec[row_vec > 1e-12]
  nv <- length(vals)
  if (nv == 0L) {
    q0 <- if (!is.null(med_delta_fallback) && is.finite(med_delta_fallback) && med_delta_fallback > 1e-30) med_delta_fallback else 1.0
    return(list(q = q0, compatible = TRUE, sparse_single = FALSE))
  }
  if (nv == 1L) {
    if (!is.null(med_delta_fallback) && is.finite(med_delta_fallback) && med_delta_fallback > 1e-30) {
      r_fb <- vals[[1L]] / med_delta_fallback
      rnd_fb <- max(round(r_fb), 1.0)
      ae_fb <- abs(r_fb - rnd_fb)
      if (ae_fb < 3e-3 && (ae_fb / rnd_fb) < 8e-4) {
        return(list(q = vals[[1L]] / rnd_fb, compatible = TRUE, sparse_single = FALSE))
      }
    }
    return(list(q = vals[[1L]], compatible = FALSE, sparse_single = TRUE))
  }
  if (nv < 5L) {
    if (!is.null(med_delta_fallback) && is.finite(med_delta_fallback) && med_delta_fallback > 1e-30) {
      ratios_fb <- vals / med_delta_fallback
      rounded_fb <- pmax(round(ratios_fb), 1.0)
      abs_err_fb <- abs(ratios_fb - rounded_fb)
      rel_err_fb <- abs_err_fb / rounded_fb
      if (max(abs_err_fb) < 3e-3 && max(rel_err_fb) < 8e-4) {
        q_ref <- sum(vals) / sum(rounded_fb)
        ratios2 <- vals / q_ref
        rounded2 <- pmax(round(ratios2), 1.0)
        if (max(abs(ratios2 - rounded2)) < 2.5e-3) {
          return(list(q = q_ref, compatible = TRUE, sparse_single = FALSE))
        }
      }
    }
    vmin <- min(vals)
    for (div in 1:5) {
      q <- vmin / div
      ratios <- vals / q
      rounded <- pmax(round(ratios), 1.0)
      abs_err <- abs(ratios - rounded)
      rel_err <- abs_err / rounded
      if (max(abs_err) < 3e-3 && max(rel_err) < 8e-4) {
        q_ref <- sum(vals) / sum(rounded)
        ratios2 <- vals / q_ref
        rounded2 <- pmax(round(ratios2), 1.0)
        if (max(abs(ratios2 - rounded2)) < 2.5e-3) {
          return(list(q = q_ref, compatible = TRUE, sparse_single = FALSE))
        }
      }
    }
    return(list(q = vmin, compatible = FALSE, sparse_single = FALSE))
  }
  q_pct <- function(v, pr) as.double(stats::quantile(v, probs = pr, names = FALSE, type = 7))
  vmin <- min(vals)
  for (div in 1:5) {
    q <- vmin / div
    ratios <- vals / q
    rounded <- pmax(round(ratios), 1.0)
    abs_err <- abs(ratios - rounded)
    rel_err <- abs_err / rounded
    if (q_pct(abs_err, 0.98) < 3e-3 && max(rel_err) < 8e-4) {
      q_ref <- sum(vals) / sum(rounded)
      ratios2 <- vals / q_ref
      rounded2 <- pmax(round(ratios2), 1.0)
      if (q_pct(abs(ratios2 - rounded2), 0.99) < 2.5e-3) {
        return(list(q = q_ref, compatible = TRUE, sparse_single = FALSE))
      }
    }
  }
  list(q = vmin, compatible = FALSE, sparse_single = FALSE)
}

.vi_apply_D_quanta_rule <- function(X, rule, forced_count = FALSE) {
  n <- nrow(X)
  if (identical(rule$mode, "unit_integer") || (!isTRUE(rule$is_count) && isTRUE(forced_count))) {
    row_ok <- apply(X, 1L, function(r) all(is.finite(r)) && all(r >= -1e-9) && max(abs(r - round(r))) <= 5e-3)
    quanta <- rep(1.0, n)
    counts <- pmax(round(X), 0.0)
    return(list(quanta = quanta, counts = counts, row_compatible = as.logical(row_ok),
                sparse_single = rep(FALSE, n), mode = "unit_integer"))
  }
  if (identical(rule$mode, "global_quantum")) {
    qg <- as.double(rule$q_global)
    ratios <- X / qg
    row_ok <- apply(ratios, 1L, function(r) all(is.finite(r)) && all(r >= -1e-9) && max(abs(r - round(r))) <= 5e-3)
    quanta <- rep(qg, n)
    counts <- pmax(round(ratios), 0.0)
    return(list(quanta = quanta, counts = counts, row_compatible = as.logical(row_ok),
                sparse_single = rep(FALSE, n), mode = "global_quantum"))
  }
  quanta <- numeric(n)
  row_ok <- logical(n)
  sp_single <- logical(n)
  med_fb <- as.double(rule$med_delta)
  for (i in seq_len(n)) {
    ri <- .vi_recover_single_row_quantum(X[i, ], med_fb)
    quanta[[i]] <- ri$q
    row_ok[[i]] <- ri$compatible
    sp_single[[i]] <- isTRUE(ri$sparse_single)
  }
  counts <- pmax(round(X / pmax(quanta, 1e-30)), 0.0)
  list(quanta = quanta, counts = counts, row_compatible = row_ok,
       sparse_single = sp_single, mode = "row_quanta")
}

.vi_detect_measurement_regime <- function(X, D_indices, explicit_exposure = NULL, force_regime = NULL) {
  n <- nrow(X); p <- ncol(X)
  D_indices <- as.integer(D_indices)
  if (identical(force_regime, "continuous")) {
    return(list(
      regime = "continuous", counts = NULL, row_quanta = NULL, quanta_mode = "continuous",
      row_compatible = rep(TRUE, n), has_external_exposure = FALSE,
      variable_exposure = FALSE, base_exposure = rep(1.0, n), base_offset = rep(0.0, n),
      med_delta_D = NULL
    ))
  }

  X_D <- X[D_indices, , drop = FALSE]
  rule_D <- .vi_fit_D_quanta_rule(X_D)
  if (!rule_D$is_count && !identical(force_regime, "count")) {
    return(list(
      regime = "continuous", counts = NULL, row_quanta = NULL, quanta_mode = "continuous",
      row_compatible = rep(TRUE, n), has_external_exposure = FALSE,
      variable_exposure = FALSE, base_exposure = rep(1.0, n), base_offset = rep(0.0, n),
      med_delta_D = NULL
    ))
  }

  applied <- .vi_apply_D_quanta_rule(X, rule_D, forced_count = identical(force_regime, "count"))
  quanta <- applied$quanta
  counts <- applied$counts
  row_compatible <- applied$row_compatible
  has_ext <- !is.null(explicit_exposure)

  if (has_ext) {
    exp_vec <- as.double(explicit_exposure)
    if (length(exp_vec) != n || any(!is.finite(exp_vec)) || any(exp_vec <= 0)) {
      stop("exposure must be a positive finite numeric vector of length nrow(X).", call. = FALSE)
    }
    log_e_ext <- log(exp_vec)
    if (max(abs(log_e_ext - mean(log_e_ext[D_indices]))) > 300.0) {
      stop("exposure spans more than 300 natural-log units relative to the D anchor; ",
           "rescale or remove degenerate near-zero exposures.", call. = FALSE)
    }
    if (any(!is.finite(counts / exp_vec))) {
      stop("counts / exposure produces non-finite rates; rescale exposure to moderate units.",
           call. = FALSE)
    }
    var_exp <- (max(log_e_ext[D_indices]) - min(log_e_ext[D_indices]) > 16.0 * .Machine$double.eps)
  } else {
    q_D <- quanta[D_indices]
    cv_quanta <- .amd_v43_np_std0(q_D) / max(mean(q_D), 1e-30)
    if (cv_quanta > 0.015) {
      c_means_D <- colMeans(counts[D_indices, , drop = FALSE])
      pos_m <- c_means_D[c_means_D > 0]
      hi_cap <- if (length(pos_m) > 10L) as.double(stats::quantile(pos_m, 0.98, names = FALSE)) else Inf
      keep_bg <- which((c_means_D > 0.0) & (c_means_D <= hi_cap))
      if (length(keep_bg) >= max(4L, min(100L, as.integer(floor(0.25 * p))))) {
        L_bg <- rowSums(counts[, keep_bg, drop = FALSE])
        med_bg <- stats::median(L_bg[D_indices])
        exp_vec <- ifelse(L_bg >= max(10.0, 0.05 * med_bg), L_bg, med_bg)
      } else {
        exp_vec <- 1.0 / pmax(quanta, 1e-12)
      }
      var_exp <- TRUE
    } else {
      C_D <- counts[D_indices, , drop = FALSE]
      gene_means <- colMeans(C_D)
      cap <- if (p >= 50L) as.double(stats::quantile(gene_means, 0.98, names = FALSE)) else Inf
      bg_mask <- (gene_means > 0.02) & (gene_means <= cap)
      min_bg <- min(50L, max(6L, as.integer(floor(0.40 * p))))
      if (sum(bg_mask) >= min_bg) {
        L_bg_D <- rowSums(C_D[, bg_mask, drop = FALSE])
        log_L <- log(pmax(L_bg_D, 1.0))
        q75_25 <- stats::quantile(log_L, c(0.75, 0.25), names = FALSE)
        iqr_log_L <- as.double(q75_25[[1L]] - q75_25[[2L]])
        if (iqr_log_L > 0.28) {
          sub_idx <- which(bg_mask)
          if (length(sub_idx) > 512L) {
            sub_idx <- sub_idx[unique(as.integer(round(seq(1, length(sub_idx), length.out = 512L))))]
          }
          G_sub <- C_D[, sub_idx, drop = FALSE]
          g_c <- sweep(G_sub, 2L, colMeans(G_sub), "-")
          l_c <- L_bg_D - mean(L_bg_D)
          denom <- sqrt(pmax(colSums(g_c * g_c) * sum(l_c * l_c), 1e-30))
          corrs <- as.double(crossprod(l_c, g_c)) / denom
          pos_frac <- mean(corrs > 0.05)
        } else {
          pos_frac <- 0.0
        }
        if (iqr_log_L > 0.28 && pos_frac > 0.70) {
          exp_vec <- pmax(rowSums(counts[, bg_mask, drop = FALSE]), 1.0)
          var_exp <- TRUE
        } else {
          exp_vec <- rep(1.0, n)
          var_exp <- FALSE
        }
      } else {
        exp_vec <- rep(1.0, n)
        var_exp <- FALSE
      }
    }
  }

  base_offset <- if (has_ext) {
    # Explicit exposure: offsets are log(e_i) minus the mean of log(e) on D only;
    # no truncation and no dependence on rows of V or E in the anchor.
    log_e_ext - mean(log_e_ext[D_indices])
  } else if (var_exp) {
    ref_scale <- exp(mean(log(pmax(exp_vec[D_indices], 1e-12))))
    log(pmax(exp_vec, 1e-12) / ref_scale)
  } else {
    rep(0.0, n)
  }

  list(
    regime = "count",
    counts = counts,
    X_raw_ref = if (!has_ext) X else NULL,
    forced_count = identical(force_regime, "count"),
    row_quanta = quanta,
    quanta_mode = applied$mode,
    med_delta_D = rule_D$med_delta,
    row_compatible = row_compatible,
    has_external_exposure = has_ext,
    variable_exposure = var_exp,
    base_exposure = exp_vec,
    base_offset = base_offset
  )
}

.vi_compute_complement_offset <- function(meas, S_columns, D_indices) {
  counts <- meas$counts
  n <- nrow(counts); p <- ncol(counts)
  D_indices <- as.integer(D_indices)

  if (isTRUE(meas$has_external_exposure)) {
    log_e <- log(meas$base_exposure)
    var_ext <- (max(log_e[D_indices]) - min(log_e[D_indices]) > 16.0 * .Machine$double.eps)
    out <- log_e - mean(log_e[D_indices])
    attr(out, "valid") <- isTRUE(all(is.finite(out)) && max(abs(out)) <= 300.0)
    attr(out, "source") <- if (var_ext) "external_exposure" else "constant_exposure"
    attr(out, "n_complement_cols") <- p
    attr(out, "comp_compatible") <- rep(TRUE, n)
    return(out)
  }

  # Internal exposure estimation MUST determine ALL parameters (quanta rule,
  # fallback median, variable-exposure activation, and row totals) strictly from
  # the untested complement columns X[, comp_idx] on D_indices, with zero
  # functional dependence on S_columns.
  mask <- rep(TRUE, p)
  s_idx <- as.integer(S_columns)
  s_idx <- s_idx[s_idx >= 1L & s_idx <= p]
  mask[s_idx] <- FALSE
  comp_idx <- which(mask)
  p_comp <- length(comp_idx)

  min_comp_req <- if (p >= 200L) 100L else max(4L, as.integer(floor(0.20 * p)))
  if (p_comp < min_comp_req || is.null(meas$X_raw_ref)) {
    out <- rep(0.0, n)
    attr(out, "valid") <- FALSE
    attr(out, "source") <- "insufficient_complement_columns"
    attr(out, "n_complement_cols") <- p_comp
    attr(out, "comp_compatible") <- rep(TRUE, n)
    return(out)
  }

  X_comp <- meas$X_raw_ref[, comp_idx, drop = FALSE]
  X_comp_D <- X_comp[D_indices, , drop = FALSE]
  rule_comp_D <- .vi_fit_D_quanta_rule(X_comp_D, min_pos_entries = 2L)
  if (!isTRUE(rule_comp_D$is_count)) {
    if (isTRUE(meas$forced_count)) {
      rule_comp_D <- list(is_count = TRUE, mode = "unit_integer", q_global = 1.0, med_delta = 1.0)
    } else {
      out <- rep(0.0, n)
      attr(out, "valid") <- FALSE
      attr(out, "source") <- "insufficient_complement_quanta"
      attr(out, "n_complement_cols") <- p_comp
      attr(out, "comp_compatible") <- rep(TRUE, n)
      return(out)
    }
  }

  app_comp <- .vi_apply_D_quanta_rule(X_comp, rule_comp_D, forced_count = isTRUE(meas$forced_count))
  C_comp <- app_comp$counts
  q_comp <- app_comp$quanta
  # A row in X_comp with <= 1 positive entry in row_quanta mode simply has sparse
  # complement counts (imputed to med_D below); >= 2 non-commensurable entries is incompatible.
  if (identical(app_comp$mode, "row_quanta") && any(app_comp$sparse_single)) {
    C_comp[app_comp$sparse_single, ] <- 0.0
  }
  comp_compatible <- app_comp$row_compatible | app_comp$sparse_single

  # Decide variable-exposure activation strictly on X_comp[D_indices, ]
  id_q_D <- if (identical(app_comp$mode, "row_quanta")) {
    pos_cnt_D <- rowSums(X_comp_D > 1e-12)
    q_comp[D_indices][pos_cnt_D >= 2L & app_comp$row_compatible[D_indices]]
  } else {
    q_comp[D_indices]
  }
  cv_q_comp <- if (length(id_q_D) >= 2L) {
    .amd_v43_np_std0(id_q_D) / max(mean(id_q_D), 1e-30)
  } else {
    0.0
  }

  C_comp_D <- C_comp[D_indices, , drop = FALSE]
  var_exp_comp <- (cv_q_comp > 0.015)
  if (!var_exp_comp) {
    gene_means_c <- colMeans(C_comp_D)
    cap_c <- if (p_comp >= 50L) as.double(stats::quantile(gene_means_c, 0.98, names = FALSE)) else Inf
    bg_mask_c <- (gene_means_c > 0.02) & (gene_means_c <= cap_c)
    min_bg_c <- min(50L, max(4L, as.integer(floor(0.40 * p_comp))))
    if (sum(bg_mask_c) >= min_bg_c) {
      L_bg_c <- rowSums(C_comp_D[, bg_mask_c, drop = FALSE])
      log_L_c <- log(pmax(L_bg_c, 1.0))
      q75_25_c <- stats::quantile(log_L_c, c(0.75, 0.25), names = FALSE)
      iqr_log_L_c <- as.double(q75_25_c[[1L]] - q75_25_c[[2L]])
      if (iqr_log_L_c > 0.28) {
        sub_idx_c <- which(bg_mask_c)
        if (length(sub_idx_c) > 512L) {
          sub_idx_c <- sub_idx_c[unique(as.integer(round(seq(1, length(sub_idx_c), length.out = 512L))))]
        }
        G_sub_c <- C_comp_D[, sub_idx_c, drop = FALSE]
        g_cc <- sweep(G_sub_c, 2L, colMeans(G_sub_c), "-")
        l_cc <- L_bg_c - mean(L_bg_c)
        denom_c <- sqrt(pmax(colSums(g_cc * g_cc) * sum(l_cc * l_cc), 1e-30))
        corrs_c <- as.double(crossprod(l_cc, g_cc)) / denom_c
        if (mean(corrs_c > 0.05) > 0.70) var_exp_comp <- TRUE
      }
    }
  }

  if (!var_exp_comp) {
    out <- rep(0.0, n)
    attr(out, "valid") <- TRUE
    attr(out, "source") <- "constant_exposure"
    attr(out, "n_complement_cols") <- p_comp
    attr(out, "comp_compatible") <- comp_compatible
    return(out)
  }

  comp_means_D <- colMeans(C_comp_D)
  pos_c <- comp_means_D[comp_means_D > 0]
  hi_cut <- if (length(pos_c) > 20L) as.double(stats::quantile(pos_c, 0.98, names = FALSE)) else Inf
  keep_local <- which((comp_means_D > 0.0) & (comp_means_D <= hi_cut))
  if (length(keep_local) < min_comp_req) {
    out <- rep(0.0, n)
    attr(out, "valid") <- FALSE
    attr(out, "source") <- "insufficient_positive_complement_columns"
    attr(out, "n_complement_cols") <- length(keep_local)
    attr(out, "comp_compatible") <- comp_compatible
    return(out)
  }

  L_trim <- rowSums(C_comp[, keep_local, drop = FALSE])
  med_D <- max(stats::median(L_trim[D_indices]), 1.0)
  floor_L <- min(10.0, 0.25 * med_D)
  L_safe <- ifelse(L_trim >= max(floor_L, 0.05 * med_D), L_trim, med_D)
  ref_D <- exp(mean(log(pmax(L_safe[D_indices], 1e-12))))
  out <- log(pmax(L_safe, 1e-12) / max(ref_D, 1e-12))
  attr(out, "valid") <- TRUE
  attr(out, "source") <- "strict_complement_exposure"
  attr(out, "n_complement_cols") <- length(keep_local)
  attr(out, "comp_compatible") <- comp_compatible
  out
}

.vi_fast_normal_scores <- function(M) {
  n <- nrow(M); p <- ncol(M)
  out <- matrix(0.0, nrow = n, ncol = p)
  inv_np1 <- 1.0 / (as.double(n) + 1.0)
  for (j in seq_len(p)) {
    ord <- order(M[, j])
    rk <- numeric(n)
    rk[ord] <- seq_len(n)
    out[, j] <- stats::qnorm(rk * inv_np1)
  }
  out
}

.vi_standardize_cols <- function(M) {
  mu <- colMeans(M)
  Mc <- sweep(M, 2L, mu, "-")
  sd_v <- sqrt(colSums(Mc * Mc) / max(nrow(M) - 1L, 1L))
  active <- which(sd_v > 1e-12)
  Z <- sweep(Mc[, active, drop = FALSE], 2L, sd_v[active], "/")
  list(Z = Z, active = active)
}

.vi_robust_bimodality_and_valley <- function(y) {
  y0 <- y - mean(y)
  s <- sqrt(mean(y0 * y0))
  if (s <= 1e-15) return(list(modal_score = 0.0, bc = 0.0, valley = 0.0, skew = 0.0, kurt = 3.0))
  z <- y0 / s
  zc <- ifelse(abs(z) <= 4.5, z, sign(z) * (4.5 + tanh(abs(z) - 4.5)))
  zc0 <- zc - mean(zc)
  zc <- zc0 / max(sqrt(mean(zc0 * zc0)), 1e-15)

  zc2 <- zc * zc
  skew <- mean(zc2 * zc)
  kurt <- mean(zc2 * zc2)
  bc <- (skew * skew + 1.0) / max(kurt, 1.0)

  qs <- as.double(stats::quantile(zc, c(0.04, 0.96), names = FALSE))
  lo_q <- qs[[1L]]; hi_q <- qs[[2L]]
  valley <- if (hi_q - lo_q < 0.4) {
    0.0
  } else {
    bw <- max(0.28, 0.75 * (as.double(length(zc))^(-0.2)))
    grid <- seq(lo_q, hi_q, length.out = 41L)
    diff_m <- outer(zc, grid, "-") / bw
    dens <- colMeans(exp(-0.5 * diff_m * diff_m))
    left_max <- cummax(dens)
    right_max <- rev(cummax(rev(dens)))
    flank <- pmin(left_max, right_max)
    rel_drop <- ifelse(flank > 1e-8, (flank - dens) / flank, 0.0)
    if (length(rel_drop) > 2L) max(rel_drop[2:(length(rel_drop) - 1L)]) else 0.0
  }
  platy_bonus <- max(0.0, (2.6 - kurt) * 0.18)
  list(
    modal_score = bc + 0.35 * valley + platy_bonus,
    bc = bc,
    valley = valley,
    skew = skew,
    kurt = kurt
  )
}

.vi_compute_knn_energy <- function(Z, k_nn = 24L) {
  n <- nrow(Z); p <- ncol(Z)
  k_eff <- min(as.integer(k_nn), max(p - 1L, 1L))
  inv_nm1 <- 1.0 / (as.double(n) - 1.0)
  energy <- numeric(p)
  blk <- 1024L
  starts <- seq.int(1L, p, by = blk)
  for (lo in starts) {
    hi <- min(p, lo + blk - 1L)
    sub_b <- crossprod(Z[, lo:hi, drop = FALSE], Z) * inv_nm1
    sub_b <- sub_b * sub_b
    rows_loc <- seq_len(hi - lo + 1L)
    sub_b[cbind(rows_loc, (lo - 1L) + rows_loc)] <- 0.0
    if (p > k_eff + 1L) {
      # Fast partial sort for top-k_eff peer squared correlations
      cut_k <- p - k_eff + 1L
      energy[lo:hi] <- apply(sub_b, 1L, function(rw) sum(sort.int(rw, partial = cut_k)[cut_k:p]))
    } else {
      energy[lo:hi] <- rowSums(sub_b)
    }
  }
  energy
}

# Linear-scale discovery views (no logarithm, no per-column standardisation):
# the geometry that Euclidean AMD will use is kept. Columns are only centred and
# the whole matrix is divided by one global root-mean-square column deviation, so
# relative column amplitudes are preserved. Leading unimodal axes (megafactors)
# are deflated in a second view so that they cannot hide multimodal directions.
.vi_build_linear_views_D <- function(X_D, meas_D) {
  n_D <- nrow(X_D)
  if (identical(meas_D$regime, "count")) {
    exp_scale <- exp(meas_D$base_offset)
    min_nnz <- max(8L, as.integer(0.012 * n_D))
    act <- which(colSums(meas_D$counts > 0) >= min_nnz)
    if (length(act) < min(32L, ncol(X_D))) act <- seq_len(ncol(X_D))
    M <- meas_D$counts[, act, drop = FALSE] / exp_scale
    cols <- act
  } else {
    M <- X_D
    cols <- seq_len(ncol(X_D))
  }
  Mc <- sweep(M, 2L, colMeans(M), "-")
  v_col <- colSums(Mc * Mc) / max(n_D - 1L, 1L)
  keep <- which(v_col > 1e-12 * max(max(v_col), 1e-300))
  views <- list()
  if (length(keep) < 4L) return(views)
  Mc <- Mc[, keep, drop = FALSE]
  cols <- cols[keep]
  g_scale <- sqrt(mean(colSums(Mc * Mc) / max(n_D - 1L, 1L)))
  Zl <- Mc / g_scale
  e_lin <- .vi_compute_knn_energy(Zl, k_nn = 24L)
  views[[1L]] <- list(name = "linear_rms", Z = Zl, active_cols = cols,
                      energy = e_lin, hint = NULL, linear = TRUE)

  p_act <- ncol(Zl)
  if (p_act >= 12L) {
    Res <- Zl
    mp_sub <- (1.0 + sqrt(as.double(p_act) / as.double(n_D)))^2
    removed <- 0L
    for (round_i in 1:2) {
      nu <- min(8L, nrow(Res), ncol(Res))
      sv <- svd(Res, nu = nu, nv = 0L)
      axes <- list()
      for (iu in seq_len(ncol(sv$u))) {
        u <- sv$u[, iu]
        bv <- .vi_robust_bimodality_and_valley(u)
        var_exp <- (sv$d[[iu]]^2) / (as.double(n_D) - 1.0)
        if (var_exp > 1.35 * mp_sub && bv$kurt > 2.45 && bv$valley < 0.08 && bv$bc < 0.54) {
          axes[[length(axes) + 1L]] <- u
        }
      }
      if (length(axes) == 0L) break
      Uq <- qr.Q(qr(do.call(cbind, axes)))
      Res <- Res - Uq %*% crossprod(Uq, Res)
      removed <- removed + length(axes)
    }
    if (removed > 0L) {
      v_r <- colSums(Res * Res) / max(n_D - 1L, 1L)
      keep_r <- which(v_r > 1e-12 * max(max(v_r), 1e-300))
      if (length(keep_r) >= 4L) {
        Rs <- Res[, keep_r, drop = FALSE] / sqrt(mean(v_r[keep_r]))
        raw_hint <- order(e_lin, decreasing = TRUE)[seq_len(min(p_act, 450L))]
        pos_map <- rep(0L, p_act)
        pos_map[keep_r] <- seq_along(keep_r)
        mapped <- pos_map[raw_hint]
        mapped <- mapped[mapped > 0L]
        views[[length(views) + 1L]] <- list(
          name = "linear_deflated", Z = Rs, active_cols = cols[keep_r],
          energy = NULL, hint = mapped, linear = TRUE
        )
      }
    }
  }
  views
}

.vi_build_views_D <- function(X_D, meas_D, discovery_scale = "stabilized") {
  if (identical(discovery_scale, "linear")) {
    return(.vi_build_linear_views_D(X_D, meas_D))
  }
  n_D <- nrow(X_D); p_tot <- ncol(X_D)
  views <- list()

  if (identical(meas_D$regime, "count")) {
    C_D <- meas_D$counts
    exp_scale <- exp(meas_D$base_offset)
    min_nnz <- max(8L, as.integer(0.012 * n_D))
    act_nnz <- which(colSums(C_D > 0) >= min_nnz)
    if (length(act_nnz) < min(32L, p_tot)) act_nnz <- seq_len(p_tot)

    rate_D <- C_D[, act_nnz, drop = FALSE] / exp_scale
    log_D <- log(rate_D + 0.375)
    st1 <- .vi_standardize_cols(log_D)
    Z_clip <- .amd_v43_clip(st1$Z, -5.5, 5.5)
    st2 <- .vi_standardize_cols(Z_clip)
    act_log <- act_nnz[st1$active[st2$active]]
    e_primary <- .vi_compute_knn_energy(st2$Z, k_nn = 24L)
    views[[1L]] <- list(name = "anscombe_log", Z = st2$Z, active_cols = act_log, energy = e_primary, hint = NULL)
    base_for_res <- st2$Z
    act_for_res <- act_log
  } else {
    med <- apply(X_D, 2L, stats::median)
    Xc_med <- sweep(X_D, 2L, med, "-")
    mad_v <- apply(abs(Xc_med), 2L, stats::median) * 1.4826
    sd_v <- apply(X_D, 2L, stats::sd)
    sc <- ifelse(mad_v > 1e-12, mad_v, sd_v)
    active0 <- which(sc > 1e-12)
    W <- .amd_v43_clip(sweep(Xc_med[, active0, drop = FALSE], 2L, sc[active0], "/"), -6.0, 6.0)
    st_num <- .vi_standardize_cols(W)
    act_raw <- active0[st_num$active]
    e_primary <- .vi_compute_knn_energy(st_num$Z, k_nn = 24L)
    views[[1L]] <- list(name = "robust_numeric", Z = st_num$Z, active_cols = act_raw, energy = e_primary, hint = NULL)

    NS <- .vi_fast_normal_scores(st_num$Z)
    st_rk <- .vi_standardize_cols(NS)
    views[[2L]] <- list(name = "normal_rank", Z = st_rk$Z, active_cols = act_raw[st_rk$active], energy = NULL, hint = NULL)
    base_for_res <- st_num$Z
    act_for_res <- act_raw
  }

  p_act <- ncol(base_for_res)
  if (p_act >= 64L) {
    m_coh <- min(p_act, 600L)
    coh_idx <- if (p_act > m_coh) order(e_primary, decreasing = TRUE)[seq_len(m_coh)] else seq_len(p_act)
    B_sub <- base_for_res[, coh_idx, drop = FALSE]
    mp_sub <- (1.0 + sqrt(as.double(ncol(B_sub)) / as.double(n_D)))^2
    sv <- svd(B_sub, nu = min(8L, nrow(B_sub), ncol(B_sub)), nv = 0L)
    unimodal_axes <- list()
    for (idx_u in seq_len(ncol(sv$u))) {
      u <- sv$u[, idx_u]
      bv <- .vi_robust_bimodality_and_valley(u)
      var_exp <- (sv$d[[idx_u]]^2) / (as.double(n_D) - 1.0)
      if (var_exp > 1.35 * mp_sub && bv$kurt > 2.82 && bv$valley < 0.08 && bv$bc < 0.54) {
        unimodal_axes[[length(unimodal_axes) + 1L]] <- u
      }
    }
    if (length(unimodal_axes) > 0L) {
      U_nuis <- qr.Q(qr(do.call(cbind, unimodal_axes)))
      Res <- base_for_res - U_nuis %*% crossprod(U_nuis, base_for_res)
      st_r0 <- .vi_standardize_cols(Res)
      st_r1 <- .vi_standardize_cols(.amd_v43_clip(st_r0$Z, -5.5, 5.5))
      kept_in_base <- st_r0$active[st_r1$active]
      m_hint <- min(p_act, 450L)
      raw_hint <- order(e_primary, decreasing = TRUE)[seq_len(m_hint)]
      pos_map <- rep(0L, p_act)
      pos_map[kept_in_base] <- seq_along(kept_in_base)
      mapped_hint <- pos_map[raw_hint]
      mapped_hint <- mapped_hint[mapped_hint > 0L]
      views[[length(views) + 1L]] <- list(
        name = "factor_residual",
        Z = st_r1$Z,
        active_cols = act_for_res[kept_in_base],
        energy = NULL,
        hint = mapped_hint
      )
    }
  }
  views
}

.vi_scan_view_candidates <- function(view_name, Z, active_cols, precomputed_energy = NULL,
                                     seed_hint = NULL, sizes = c(10L, 16L, 24L, 32L, 48L),
                                     linear_scale = FALSE) {
  n <- nrow(Z); p <- ncol(Z)
  valid_sizes <- sizes[sizes <= p]
  if (length(valid_sizes) == 0L) return(list())
  max_s <- max(valid_sizes)

  # Marginal shape screening is scale free; in linear views the columns keep
  # their relative amplitude, so the shape statistics use unit-variance copies.
  Z_shape <- if (isTRUE(linear_scale)) {
    sweep(Z, 2L, pmax(apply(Z, 2L, stats::sd), 1e-12), "/")
  } else {
    Z
  }
  zc_clip <- .amd_v43_clip(Z_shape, -4.5, 4.5)
  zc2_col <- zc_clip * zc_clip
  m3 <- colMeans(zc2_col * zc_clip)
  m4 <- pmax(colMeans(zc2_col * zc2_col), 1.0)
  marg_bc <- (m3 * m3 + 1.0) / m4
  top_b_idx <- order(marg_bc, decreasing = TRUE)[seq_len(min(p, 160L))]
  top_p_idx <- order(m4, decreasing = FALSE)[seq_len(min(p, 110L))]

  seed_cols <- if (!is.null(precomputed_energy)) {
    top_e_idx <- order(precomputed_energy, decreasing = TRUE)[seq_len(min(p, 300L))]
    sort(unique(c(top_e_idx, top_b_idx, top_p_idx)))
  } else if (!is.null(seed_hint) && length(seed_hint) > 0L) {
    sort(unique(c(seed_hint, top_b_idx, top_p_idx)))
  } else {
    sort(unique(c(top_b_idx, top_p_idx)))
  }

  pool_by_s <- lapply(valid_sizes, function(s) list(modal = list(), platy = list(), coh = list()))
  names(pool_by_s) <- as.character(valid_sizes)

  keep_top <- function(lst, score, sup, w, cap_k) {
    n_l <- length(lst)
    if (n_l < cap_k) {
      lst[[n_l + 1L]] <- list(score = score, sup = sup, w = w)
      return(lst)
    }
    min_i <- which.min(vapply(lst, `[[`, numeric(1L), "score"))
    if (score > lst[[min_i]]$score) {
      lst[[min_i]] <- list(score = score, sup = sup, w = w)
    }
    lst
  }

  C_seeds <- crossprod(Z[, seed_cols, drop = FALSE], Z) / (as.double(n) - 1.0)
  for (r_idx in seq_len(nrow(C_seeds))) {
    v <- C_seeds[r_idx, ]
    av <- abs(v)
    if (p > max_s) {
      cut_val <- sort.int(av, partial = p - max_s + 1L)[[p - max_s + 1L]]
      top_cand <- which(av >= cut_val)
      idx <- top_cand[order(av[top_cand], decreasing = TRUE)][seq_len(max_s)]
    } else {
      idx <- order(av, decreasing = TRUE)
    }

    for (s in valid_sizes) {
      sk <- as.character(s)
      sup <- idx[seq_len(s)]
      w <- v[sup]
      nrm <- sqrt(sum(w * w))
      if (nrm <= 1e-15) next
      w <- w / nrm
      B <- Z[, sup, drop = FALSE]
      w <- as.double(crossprod(B, B %*% w))
      w <- w / max(sqrt(sum(w * w)), 1e-30)
      y <- as.double(B %*% w)
      sy <- .amd_v43_np_std0(y)
      if (sy <= 1e-15) next
      y <- (y - mean(y)) / sy
      mean_r2 <- if (isTRUE(linear_scale)) {
        mean((as.double(crossprod(Z_shape[, sup, drop = FALSE], y)) / as.double(n))^2)
      } else {
        (sy * sy) / as.double(s)
      }
      if (mean_r2 < (1.0 / as.double(s)) + 1.6 / as.double(n)) next

      yc <- .amd_v43_clip(y, -4.5, 4.5)
      yc2 <- yc * yc
      z4 <- mean(yc2 * yc2)
      z3 <- mean(yc2 * yc)
      bc_fast <- (z3 * z3 + 1.0) / max(z4, 1.0)
      coh_bonus <- 0.10 * log1p(as.double(s) * mean_r2)
      weak_score <- log1p(as.double(s) * mean_r2) * (bc_fast + 0.5) / max(z4 / 3.0, 0.65)

      pool_by_s[[sk]]$modal <- keep_top(pool_by_s[[sk]]$modal, bc_fast + coh_bonus, sup, w, 12L)
      pool_by_s[[sk]]$platy <- keep_top(pool_by_s[[sk]]$platy, -z4 + coh_bonus, sup, w, 12L)
      pool_by_s[[sk]]$coh   <- keep_top(pool_by_s[[sk]]$coh,   weak_score, sup, w, 10L)
    }
  }

  seen_supports <- new.env(hash = TRUE, parent = emptyenv())
  active_seeds <- list()
  for (s in valid_sizes) {
    sk <- as.character(s)
    combined <- c(pool_by_s[[sk]]$modal, pool_by_s[[sk]]$platy, pool_by_s[[sk]]$coh)
    for (it in combined) {
      key0 <- paste(sort.int(it$sup), collapse = ",")
      if (exists(key0, envir = seen_supports, inherits = FALSE)) next
      assign(key0, TRUE, envir = seen_supports)
      w_init <- it$w / max(sqrt(sum(it$w^2)), 1e-30)
      B0 <- Z[, it$sup, drop = FALSE]
      y_init <- as.double(B0 %*% w_init)
      y_init <- (y_init - mean(y_init)) / max(.amd_v43_np_std0(y_init), 1e-15)
      bv0 <- .vi_robust_bimodality_and_valley(y_init)
      B0_coh <- if (isTRUE(linear_scale)) Z_shape[, it$sup, drop = FALSE] else B0
      coh0 <- mean((as.double(crossprod(B0_coh, y_init)) / as.double(n))^2)
      obj0 <- bv0$modal_score + 0.12 * log1p(as.double(s) * coh0)
      active_seeds[[length(active_seeds) + 1L]] <- list(
        s = s, sup = it$sup, w = w_init, y = y_init, obj = obj0, alive = TRUE
      )
    }
  }

  for (rnd in 1:3) {
    live_idx <- which(vapply(active_seeds, function(sd) isTRUE(sd$alive), logical(1L)))
    if (length(live_idx) == 0L) break
    Y_list <- list()
    valid_live <- integer(0L)
    for (idx_m in live_idx) {
      sd <- active_seeds[[idx_m]]
      B <- Z[, sd$sup, drop = FALSE]
      w_new <- as.double(crossprod(B, sd$y))
      nrm <- sqrt(sum(w_new * w_new))
      if (nrm <= 1e-15) { active_seeds[[idx_m]]$alive <- FALSE; next }
      w_new <- w_new / nrm
      yc <- as.double(B %*% w_new)
      sy <- .amd_v43_np_std0(yc)
      if (sy <= 1e-15) { active_seeds[[idx_m]]$alive <- FALSE; next }
      yc <- (yc - mean(yc)) / sy
      Y_list[[length(Y_list) + 1L]] <- yc
      valid_live <- c(valid_live, idx_m)
    }
    if (length(valid_live) == 0L) break
    Y_batch <- do.call(rbind, Y_list)
    Corrs_batch <- (Y_batch %*% Z) / as.double(n)

    for (row_b in seq_along(valid_live)) {
      idx_m <- valid_live[[row_b]]
      sd <- active_seeds[[idx_m]]
      k_take <- min(sd$s, p)
      corrs <- Corrs_batch[row_b, ]
      ac <- abs(corrs)
      if (p > k_take) {
        cut_c <- sort.int(ac, partial = p - k_take + 1L)[[p - k_take + 1L]]
        tc <- which(ac >= cut_c)
        cand_sup <- tc[order(ac[tc], decreasing = TRUE)][seq_len(k_take)]
      } else {
        cand_sup <- order(ac, decreasing = TRUE)
      }
      w_c <- corrs[cand_sup]
      B_c <- Z[, cand_sup, drop = FALSE]
      for (pw in 1:3) {
        w_c <- as.double(crossprod(B_c, B_c %*% w_c))
        w_c <- w_c / max(sqrt(sum(w_c * w_c)), 1e-30)
      }
      y_c <- as.double(B_c %*% w_c)
      y_c <- (y_c - mean(y_c)) / max(.amd_v43_np_std0(y_c), 1e-15)
      neff <- (sum(abs(w_c))^2) / max(sum(w_c * w_c), 1e-30)
      if (neff < min(5.0, 0.45 * k_take)) {
        active_seeds[[idx_m]]$alive <- FALSE
        next
      }
      bv_c <- .vi_robust_bimodality_and_valley(y_c)
      Bc_coh <- if (isTRUE(linear_scale)) Z_shape[, cand_sup, drop = FALSE] else B_c
      coh_c <- mean((as.double(crossprod(Bc_coh, y_c)) / as.double(n))^2)
      obj_c <- bv_c$modal_score + 0.12 * log1p(as.double(k_take) * coh_c)
      if (obj_c > sd$obj + 1e-4) {
        active_seeds[[idx_m]]$sup <- cand_sup
        active_seeds[[idx_m]]$w <- w_c
        active_seeds[[idx_m]]$y <- y_c
        active_seeds[[idx_m]]$obj <- obj_c
      } else {
        active_seeds[[idx_m]]$alive <- FALSE
      }
    }
  }

  seen_final <- new.env(hash = TRUE, parent = emptyenv())
  candidates <- list()
  for (sd in active_seeds) {
    fkey <- paste(sort.int(sd$sup), collapse = ",")
    if (exists(fkey, envir = seen_final, inherits = FALSE)) next
    assign(fkey, TRUE, envir = seen_final)
    bv <- .vi_robust_bimodality_and_valley(sd$y)
    B_ref <- if (isTRUE(linear_scale)) Z_shape[, sd$sup, drop = FALSE] else Z[, sd$sup, drop = FALSE]
    corrs_in <- as.double(crossprod(B_ref, sd$y)) / as.double(n)
    mean_r2 <- mean(corrs_in * corrs_in)
    neff <- (sum(abs(sd$w))^2) / max(sum(sd$w^2), 1e-30)
    excess_eig <- as.double(sd$s) * mean_r2 - 1.0
    if (neff < min(4.5, 0.40 * sd$s) || excess_eig < 0.95) next
    coh_gate <- tanh(0.45 * max(0.0, excess_eig - 0.50))
    orig_cols <- sort.int(as.integer(active_cols[sd$sup]))
    candidates[[length(candidates) + 1L]] <- list(
      view = view_name,
      size = length(orig_cols),
      columns = orig_cols,
      y = sd$y,
      modal_score = bv$modal_score * coh_gate + 0.16 * log1p(excess_eig),
      bc = bv$bc,
      valley = bv$valley,
      skewness = bv$skew,
      kurtosis = bv$kurt,
      coherence = mean_r2,
      neff = neff
    )
  }
  candidates
}

.vi_discover_candidate_blocks <- function(X_D, meas_D, max_directions = 6L, max_block_size = 96L,
                                          discovery_scale = "stabilized") {
  n_D <- nrow(X_D)
  views <- .vi_build_views_D(X_D, meas_D, discovery_scale = discovery_scale)
  all_cands <- list()
  for (vw in views) {
    sc <- .vi_scan_view_candidates(vw$name, vw$Z, vw$active_cols, precomputed_energy = vw$energy,
                                   seed_hint = vw$hint, linear_scale = isTRUE(vw$linear))
    if (length(sc) > 0L) all_cands <- c(all_cands, sc)
  }

  if (length(all_cands) == 0L) {
    sd_v <- if (identical(discovery_scale, "linear") && identical(meas_D$regime, "count")) {
      apply(meas_D$counts / exp(meas_D$base_offset), 2L, stats::sd)
    } else {
      apply(X_D, 2L, stats::sd)
    }
    cols <- sort.int(order(sd_v, decreasing = TRUE)[seq_len(min(16L, ncol(X_D)))])
    return(list(
      blocks = list(list(block_id = "block1", kind = "fallback", view = "fallback", columns = cols, proposals = list(cols))),
      n_candidates_scanned = 0L,
      views_used = vapply(views, `[[`, character(1L), "name")
    ))
  }

  ord_modal <- order(-vapply(all_cands, `[[`, numeric(1L), "modal_score"),
                      vapply(all_cands, `[[`, integer(1L), "size"))
  ord_platy <- order(vapply(all_cands, function(c) c$kurtosis - 0.25 * log1p(c$size * c$coherence), numeric(1L)),
                     vapply(all_cands, `[[`, integer(1L), "size"))
  ord_weak  <- order(-vapply(all_cands, function(c) log1p(c$size * c$coherence) * (c$bc + 0.45) / max(c$kurtosis / 3.0, 0.65), numeric(1L)),
                      vapply(all_cands, `[[`, integer(1L), "size"))

  chosen_dirs <- list()
  try_add <- function(pool, limit_add, corr_cap = 0.72) {
    added <- 0L
    for (cand in pool) {
      if (length(chosen_dirs) >= max_directions || added >= limit_add) break
      ok <- TRUE
      for (prev in chosen_dirs) {
        if (abs(sum(cand$y * prev$y) / as.double(n_D)) >= corr_cap) { ok <- FALSE; break }
      }
      if (ok) {
        chosen_dirs[[length(chosen_dirs) + 1L]] <<- cand
        added <- added + 1L
      }
    }
  }

  res_cands <- Filter(function(c) identical(c$view, "factor_residual"), all_cands)
  if (length(res_cands) > 0L) {
    res_mod <- res_cands[order(-vapply(res_cands, `[[`, numeric(1L), "modal_score"),
                                vapply(res_cands, `[[`, integer(1L), "size"))]
    res_wk  <- res_cands[order(-vapply(res_cands, function(c) log1p(c$size * c$coherence) * (c$bc + 0.45) / max(c$kurtosis / 3.0, 0.65), numeric(1L)),
                                vapply(res_cands, `[[`, integer(1L), "size"))]
    try_add(res_mod, 2L, 0.72)
    try_add(res_wk, 1L, 0.75)
  }
  try_add(all_cands[ord_modal], 3L, 0.72)
  try_add(all_cands[ord_platy], 1L, 0.72)
  try_add(all_cands[ord_weak],  1L, 0.75)

  blocks <- list()
  seen_sets <- new.env(hash = TRUE, parent = emptyenv())
  has_vec_in_list <- function(lst, v) any(vapply(lst, function(u) identical(as.integer(u), as.integer(v)), logical(1L)))

  for (rep_c in chosen_dirs) {
    base_cols <- rep_c$columns
    larger_nb <- list(); smaller_nb <- list()
    for (q in all_cands) {
      if (!identical(q$view, rep_c$view) || q$size == rep_c$size) next
      corr <- abs(sum(rep_c$y * q$y) / as.double(n_D))
      if (corr < 0.78) next
      inter_len <- length(intersect(q$columns, base_cols))
      min_len <- min(length(q$columns), length(base_cols))
      if (inter_len / max(min_len, 1L) >= 0.75) {
        un_all <- union(base_cols, q$columns)
        if (length(q$columns) > length(base_cols) && length(un_all) <= max_block_size) {
          larger_nb[[length(larger_nb) + 1L]] <- list(q = q, score = q$modal_score * corr)
        } else if (length(q$columns) < length(base_cols)) {
          smaller_nb[[length(smaller_nb) + 1L]] <- list(q = q, score = q$modal_score * corr)
        }
      }
    }

    proposals <- list(sort.int(base_cols))
    union_cols <- base_cols
    if (length(larger_nb) > 0L) {
      best_lg <- larger_nb[[which.max(vapply(larger_nb, `[[`, numeric(1L), "score"))]]$q
      union_cols <- union(union_cols, best_lg$columns)
      lg_s <- sort.int(best_lg$columns)
      if (!has_vec_in_list(proposals, lg_s)) proposals[[length(proposals) + 1L]] <- lg_s
    }
    if (length(smaller_nb) > 0L) {
      best_sm <- smaller_nb[[which.max(vapply(smaller_nb, `[[`, numeric(1L), "score"))]]$q
      sm_s <- sort.int(best_sm$columns)
      if (!has_vec_in_list(proposals, sm_s)) proposals[[length(proposals) + 1L]] <- sm_s
    }
    full_sorted <- sort.int(as.integer(union_cols))
    if (!has_vec_in_list(proposals, full_sorted)) proposals <- c(list(full_sorted), proposals)

    tkey <- paste(full_sorted, collapse = ",")
    if (exists(tkey, envir = seen_sets, inherits = FALSE)) next
    dup_jacc <- any(vapply(blocks, function(pb) {
      length(intersect(full_sorted, pb$columns)) / max(length(union(full_sorted, pb$columns)), 1L) > 0.82
    }, logical(1L)))
    if (dup_jacc) next
    assign(tkey, TRUE, envir = seen_sets)
    blocks[[length(blocks) + 1L]] <- list(
      block_id = paste0("block", length(blocks) + 1L),
      kind = "single_axis",
      view = rep_c$view,
      columns = full_sorted,
      proposals = proposals,
      modal_score = rep_c$modal_score,
      bc = rep_c$bc,
      valley = rep_c$valley,
      kurtosis = rep_c$kurtosis,
      skewness = rep_c$skewness,
      y = rep_c$y
    )
  }

  single_blocks <- blocks
  pair_candidates <- list()
  if (length(single_blocks) >= 2L) {
    for (i in seq_len(length(single_blocks) - 1L)) {
      for (j in (i + 1L):length(single_blocks)) {
        bi <- single_blocks[[i]]; bj <- single_blocks[[j]]
        if (bi$bc < 0.44 || bj$bc < 0.44) next
        union_ij <- sort.int(as.integer(union(bi$columns, bj$columns)))
        tkey <- paste(union_ij, collapse = ",")
        if (length(union_ij) > max_block_size || exists(tkey, envir = seen_sets, inherits = FALSE)) next
        overlap <- length(intersect(bi$columns, bj$columns))
        yi <- bi$y; yj <- bj$y
        r_lin <- abs(sum(yi * yj) / as.double(n_D))
        y2i <- yi * yi - 1.0; y2j <- yj * yj - 1.0
        r_quad <- abs(sum(y2i * y2j) / max(sqrt(sum(y2i^2) * sum(y2j^2)), 1e-30))
        if (overlap >= 3L || r_lin >= 0.18 || r_quad >= 0.12) {
          pscore <- 0.5 * (bi$modal_score + bj$modal_score) + 0.25 * (r_lin + r_quad) + 0.02 * overlap
          pair_candidates[[length(pair_candidates) + 1L]] <- list(score = pscore, union_ij = union_ij, bi = bi, bj = bj)
        }
      }
    }
  }

  if (length(pair_candidates) > 0L) {
    pair_candidates <- pair_candidates[order(-vapply(pair_candidates, `[[`, numeric(1L), "score"))]
    pairs_added <- 0L
    for (pc in pair_candidates) {
      if (pairs_added >= 2L) break
      tkey <- paste(pc$union_ij, collapse = ",")
      if (exists(tkey, envir = seen_sets, inherits = FALSE)) next
      if (any(vapply(blocks, function(pb) length(intersect(pc$union_ij, pb$columns)) / max(length(union(pc$union_ij, pb$columns)), 1L) > 0.82, logical(1L)))) next
      assign(tkey, TRUE, envir = seen_sets)
      pairs_added <- pairs_added + 1L
      blocks[[length(blocks) + 1L]] <- list(
        block_id = paste0("block", length(blocks) + 1L),
        kind = "simplex_pair",
        view = paste0(pc$bi$view, "+", pc$bj$view),
        columns = pc$union_ij,
        proposals = list(pc$union_ij),
        modal_score = pc$score,
        bc = max(pc$bi$bc, pc$bj$bc),
        valley = max(pc$bi$valley, pc$bj$valley),
        kurtosis = min(pc$bi$kurtosis, pc$bj$kurtosis),
        skewness = 0.5 * (pc$bi$skewness + pc$bj$skewness)
      )
    }

    if (length(pair_candidates) >= 2L) {
      p1 <- pair_candidates[[1L]]
      for (idx_p2 in 2:length(pair_candidates)) {
        p2 <- pair_candidates[[idx_p2]]
        if (length(intersect(c(p1$bi$block_id, p1$bj$block_id), c(p2$bi$block_id, p2$bj$block_id))) >= 1L) {
          tri_union <- sort.int(as.integer(union(p1$union_ij, p2$union_ij)))
          tkey <- paste(tri_union, collapse = ",")
          if (length(tri_union) <= max_block_size &&
              !exists(tkey, envir = seen_sets, inherits = FALSE) &&
              !any(vapply(blocks, function(pb) length(intersect(tri_union, pb$columns)) / max(length(union(tri_union, pb$columns)), 1L) > 0.85, logical(1L)))) {
            assign(tkey, TRUE, envir = seen_sets)
            blocks[[length(blocks) + 1L]] <- list(
              block_id = paste0("block", length(blocks) + 1L),
              kind = "simplex_triple",
              view = "multi_axis_3d",
              columns = tri_union,
              proposals = list(tri_union),
              modal_score = p1$score,
              bc = max(p1$bi$bc, p1$bj$bc, p2$bi$bc, p2$bj$bc),
              valley = max(p1$bi$valley, p1$bj$valley),
              kurtosis = min(p1$bi$kurtosis, p1$bj$kurtosis),
              skewness = 0.0
            )
            break
          }
        }
      }
    }
  }

  for (i in seq_along(blocks)) blocks[[i]]$y <- NULL
  list(
    blocks = blocks,
    n_candidates_scanned = length(all_cands),
    views_used = vapply(views, `[[`, character(1L), "name")
  )
}

.vi_nb_ll_colwise <- function(Y, eta, sh) {
  n <- nrow(Y); p <- ncol(Y)
  log_sh <- matrix(rep(log(sh), each = n), nrow = n, ncol = p)
  sh_mat <- matrix(rep(sh, each = n), nrow = n, ncol = p)
  mx <- pmax(log_sh, eta)
  den <- mx + log(exp(log_sh - mx) + exp(eta - mx))
  lgamma(Y + sh_mat) - lgamma(sh_mat) - lgamma(Y + 1.0) + sh_mat * (log_sh - den) + Y * (eta - den)
}

# Two internal folds on D: odd/even rows by default (as in 0.5.0), or whole
# blocks when block identifiers are supplied (so that rows of one block never
# serve as training and held-out data of the same fold pair).
.vi_prune_folds <- function(n, block_D = NULL) {
  if (is.null(block_D)) {
    return(list(A = seq.int(1L, n, by = 2L), B = seq.int(2L, n, by = 2L),
                viable = (n >= 8L)))
  }
  # With block identifiers the folds are ALWAYS whole blocks: there is no
  # fallback to row-level splitting. Blocks are assigned greedily by decreasing
  # size to the lighter fold (deterministic, balanced). If two whole-block folds
  # with at least four rows each cannot be formed, `viable` is FALSE and the
  # caller keeps the unpruned candidate block.
  b <- as.character(block_D)
  ub <- unique(b)
  if (length(ub) < 2L) {
    return(list(A = integer(0L), B = integer(0L), viable = FALSE))
  }
  sz <- vapply(ub, function(u) sum(b == u), integer(1L))
  ord <- order(-sz, seq_along(ub))
  blocks_A <- character(0L); blocks_B <- character(0L)
  n_A <- 0L; n_B <- 0L
  for (idx_u in ord) {
    if (n_A < n_B || (n_A == n_B && length(blocks_A) <= length(blocks_B))) {
      blocks_A <- c(blocks_A, ub[[idx_u]])
      n_A <- n_A + sz[[idx_u]]
    } else {
      blocks_B <- c(blocks_B, ub[[idx_u]])
      n_B <- n_B + sz[[idx_u]]
    }
  }
  idx_A <- which(b %in% blocks_A)
  idx_B <- which(b %in% blocks_B)
  viable <- (length(blocks_A) >= 1L && length(blocks_B) >= 1L &&
             length(idx_A) >= 4L && length(idx_B) >= 4L)
  list(A = idx_A, B = idx_B, viable = viable)
}

.vi_prune_count_support_on_D <- function(Y_D, offset_D, columns, seed_val = 2026L,
                                         discovery_scale = "stabilized", block_D = NULL) {
  if (identical(discovery_scale, "linear")) {
    # Purely linear route: exposure-adjusted rates, no logarithm and no
    # per-column standardisation.
    return(.vi_prune_continuous_support_on_D(
      Y_D / exp(offset_D), columns, seed_val = seed_val,
      discovery_scale = "linear", block_D = block_D, min_size = 5L
    ))
  }
  n <- nrow(Y_D); p <- ncol(Y_D)
  cols_arr <- as.integer(columns)
  if (p <= 8L) return(list(sort.int(cols_arr)))

  fl0 <- .vi_prune_folds(n, block_D)
  if (!isTRUE(fl0$viable)) return(list(sort.int(cols_arr)))
  idx_A <- fl0$A
  idx_B <- fl0$B
  exp_off <- exp(offset_D)
  Y_rate <- Y_D / exp_off
  L_all <- log(Y_rate + 0.375)
  sd_all <- apply(L_all, 2L, stats::sd)
  Z_all <- sweep(sweep(L_all, 2L, colMeans(L_all), "-"), 2L, ifelse(sd_all > 1e-12, sd_all, 1.0), "/")

  best_block_tot <- -1e18
  best_oof_gain <- numeric(p)
  folds <- list(list(idx_A, idx_B), list(idx_B, idx_A))

  for (K in 2:4) {
    llK_fold_sum <- numeric(p)
    ll0_env <- list()
    ll0_n <- list()
    for (fl in folds) {
      tr <- fl[[1L]]; te <- fl[[2L]]
      Y_tr <- Y_D[tr, , drop = FALSE]; Y_te <- Y_D[te, , drop = FALSE]
      off_tr <- offset_D[tr]; off_te <- offset_D[te]
      Z_tr <- Z_all[tr, , drop = FALSE]
      L_tr <- L_all[tr, , drop = FALSE]; L_te <- L_all[te, , drop = FALSE]

      mu0_tr <- pmax(colMeans(Y_rate[tr, , drop = FALSE]), 0.015)
      L_tr_mean <- colMeans(L_tr)
      res0_tr <- sweep(L_tr, 2L, L_tr_mean, "-")
      sv0 <- svd(res0_tr, nu = 0L)

      sv_z <- svd(sweep(Z_tr, 2L, colMeans(Z_tr), "-"), nv = 0L)
      r_sub <- min(K + 1L, ncol(sv_z$u))
      lab_tr <- .vi_kmeans_pp(sweep(sv_z$u[, seq_len(r_sub), drop = FALSE], 2L, sv_z$d[seq_len(r_sub)], "*"),
                              K, n_init = 6L, seed = as.integer((seed_val + K) %% 2147483647))

      centers_L <- matrix(0.0, nrow = K, ncol = p)
      for (k_i in seq_len(K)) {
        mk <- which(lab_tr == k_i)
        centers_L[k_i, ] <- if (length(mk) >= 3L) colMeans(L_tr[mk, , drop = FALSE]) else L_tr_mean
      }
      resK_tr <- L_tr - centers_L[lab_tr, , drop = FALSE]
      svK <- svd(resK_tr, nu = 0L, nv = 1L)
      v1_K <- svK$v[, 1L]
      zK_tr <- as.double(resK_tr %*% v1_K)
      zK_std <- max(.amd_v43_np_std0(zK_tr), 1e-8)
      mp_k <- (1.0 + sqrt(as.double(p) / as.double(length(tr))))^2
      has_bK <- ((svK$d[[1L]]^2) / max(length(tr) - 1L, 1L)) > (1.25 * mp_k * mean(apply(resK_tr, 2L, stats::var)))
      bK <- if (has_bK) .amd_v43_clip(as.double(crossprod(zK_tr / zK_std, resK_tr)) / length(tr), -1.5, 1.5) else numeric(p)

      r_max <- max(1L, min((K - 1L) + (if (has_bK) 1L else 0L), 3L, p - 2L))
      V_all <- t(sv0$v[, seq_len(r_max), drop = FALSE])  # r_max x p
      Z0_tr_all <- tcrossprod(res0_tr, V_all)            # n_tr x r_max
      Z0_sd_all <- pmax(apply(Z0_tr_all, 2L, .amd_v43_np_std0), 1e-8)
      Z0_tr_n_all <- sweep(Z0_tr_all, 2L, Z0_sd_all, "/")
      B_all <- .amd_v43_clip(crossprod(Z0_tr_n_all, res0_tr) / length(tr), -1.5, 1.5)  # r_max x p

      a_disp <- log(mu0_tr) - 0.5 * (B_all[1L, ]^2)
      pred_disp <- exp(.amd_v43_clip(outer(off_tr, a_disp, "+") + outer(Z0_tr_n_all[, 1L], B_all[1L, ]), -12.0, 12.0))
      extra0 <- colMeans((Y_tr - pred_disp)^2 - Y_tr)
      avg_tr <- pmax(colMeans(Y_tr), 0.02)
      sh <- .amd_v43_clip((avg_tr * avg_tr) / pmax(extra0, 1e-4), 0.5, 250.0)

      res0_te <- sweep(L_te, 2L, L_tr_mean, "-")
      tot_proj_all <- tcrossprod(res0_te, V_all)

      for (d_null in sort(unique(c(0L, 1L, r_max)))) {
        dk <- as.character(d_null)
        if (d_null == 0L) {
          eta_d <- outer(off_te, log(mu0_tr), "+")
        } else {
          B_d <- B_all[seq_len(d_null), , drop = FALSE]
          a_d <- log(mu0_tr) - 0.5 * colSums(B_d * B_d)
          lin_d <- matrix(0.0, nrow = nrow(L_te), ncol = p)
          for (r_i in seq_len(d_null)) {
            vr <- V_all[r_i, ]
            zr_loo <- (tot_proj_all[, r_i] - sweep(res0_te, 2L, vr, "*")) / Z0_sd_all[[r_i]]
            lin_d <- lin_d + sweep(zr_loo, 2L, B_d[r_i, ], "*")
          }
          eta_d <- outer(off_te, a_d, "+") + lin_d
        }
        ll_d <- colSums(.vi_nb_ll_colwise(Y_te, eta_d, sh))
        ll0_env[[dk]] <- if (is.null(ll0_env[[dk]])) ll_d else (ll0_env[[dk]] + ll_d)
        ll0_n[[dk]] <- (if (is.null(ll0_n[[dk]])) 0L else ll0_n[[dk]]) + length(te)
      }

      aK <- matrix(0.0, nrow = K, ncol = p)
      pi_K <- numeric(K)
      for (k_i in seq_len(K)) {
        mk <- which(lab_tr == k_i)
        cnt_k <- length(mk)
        pi_K[[k_i]] <- as.double(max(cnt_k, 1L)) / as.double(length(tr) + K)
        aK[k_i, ] <- if (cnt_k >= 4L) log(pmax(colMeans(Y_rate[tr[mk], , drop = FALSE]), 0.015)) else log(mu0_tr)
      }
      pi_K <- pi_K / sum(pi_K)
      log_pi <- log(pi_K)
      aK <- sweep(aK, 2L, 0.5 * (bK * bK), "-")

      n_te <- length(te)
      ll_te_k <- array(0.0, dim = c(n_te, K, p))
      for (k_i in seq_len(K)) {
        rk_te <- sweep(L_te, 2L, centers_L[k_i, ], "-")
        tot_rk <- as.double(rk_te %*% v1_K)
        z_loo <- (tot_rk - sweep(rk_te, 2L, v1_K, "*")) / zK_std
        eta_k <- outer(off_te, aK[k_i, ], "+") + sweep(z_loo, 2L, bK, "*")
        ll_te_k[, k_i, ] <- .vi_nb_ll_colwise(Y_te, eta_k, sh)
      }
      tot_ll_k <- sweep(apply(ll_te_k, c(1L, 2L), sum), 2L, log_pi, "+")
      for (j_col in seq_len(p)) {
        loo_j <- tot_ll_k - ll_te_k[, , j_col]
        mx_w <- apply(loo_j, 1L, max)
        lse_w <- mx_w + log(rowSums(exp(loo_j - mx_w)))
        log_w_j <- loo_j - lse_w
        term_j <- log_w_j + ll_te_k[, , j_col]
        mx_t <- apply(term_j, 1L, max)
        llK_fold_sum[[j_col]] <- llK_fold_sum[[j_col]] + sum(mx_t + log(rowSums(exp(term_j - mx_t))))
      }
    }

    # Only null alternatives scored on every held-out observation of both folds
    # may enter the comparison with the mixture (equal coverage).
    full_cov <- vapply(names(ll0_env), function(dk) identical(as.integer(ll0_n[[dk]]), as.integer(n)), logical(1L))
    ll0_mat <- do.call(rbind, ll0_env[full_cov])
    ll0_best_col <- apply(ll0_mat, 2L, max)
    oof_gain_K <- llK_fold_sum - ll0_best_col
    proper_sum <- sum(pmax(oof_gain_K, -1.5))
    if (proper_sum > best_block_tot) {
      best_block_tot <- proper_sum
      best_oof_gain <- oof_gain_K
    }
  }

  has_vec <- function(lst, v) any(vapply(lst, function(u) identical(as.integer(u), as.integer(v)), logical(1L)))
  proposals <- list()
  max_g <- max(best_oof_gain)
  thr_ladder <- if (max_g < 9.0) c(1.40, 0.30, -0.35) else c(max(3.60, 0.065 * max_g), 1.80, 0.35)
  for (thr in thr_ladder) {
    idx_t <- which(best_oof_gain > thr)
    if (length(idx_t) >= 5L) {
      c_t <- sort.int(cols_arr[idx_t])
      if (!has_vec(proposals, c_t)) proposals[[length(proposals) + 1L]] <- c_t
    }
  }
  if (length(proposals) == 0L) {
    k_top <- min(max(8L, p %/% 2L), p)
    top_idx <- order(best_oof_gain, decreasing = TRUE)[seq_len(k_top)]
    proposals[[1L]] <- sort.int(cols_arr[top_idx])
  }
  full_sorted <- sort.int(cols_arr)
  if (length(full_sorted) <= 10L && !has_vec(proposals, full_sorted)) {
    proposals[[length(proposals) + 1L]] <- full_sorted
  }
  proposals[seq_len(min(3L, length(proposals)))]
}

.vi_prune_continuous_support_on_D <- function(X_D, columns, seed_val = 2026L,
                                              discovery_scale = "stabilized", block_D = NULL,
                                              min_size = 4L) {
  min_size <- as.integer(min_size)
  n <- nrow(X_D); p <- ncol(X_D)
  cols_arr <- as.integer(columns)
  if (p <= 8L) return(list(sort.int(cols_arr)))

  mu <- colMeans(X_D)
  sd_v <- if (identical(discovery_scale, "linear")) {
    # One global root-mean-square deviation: relative column amplitudes survive.
    rep(max(sqrt(mean(apply(X_D, 2L, stats::var))), 1e-12), p)
  } else {
    pmax(apply(X_D, 2L, stats::sd), 1e-12)
  }
  Z <- sweep(sweep(X_D, 2L, mu, "-"), 2L, sd_v, "/")
  fl0 <- .vi_prune_folds(n, block_D)
  if (!isTRUE(fl0$viable)) return(list(sort.int(cols_arr)))
  idx_A <- fl0$A
  idx_B <- fl0$B

  best_block_tot <- -1e18
  best_oof_gain <- numeric(p)
  folds <- list(list(idx_A, idx_B), list(idx_B, idx_A))

  for (K in 2:4) {
    llK_fold_sum <- numeric(p)
    ll0_env <- list()
    ll0_n <- list()
    for (fl in folds) {
      tr <- fl[[1L]]; te <- fl[[2L]]
      Z_tr <- Z[tr, , drop = FALSE]; Z_te <- Z[te, , drop = FALSE]
      mu_tr <- colMeans(Z_tr)
      Z_tr_c <- sweep(Z_tr, 2L, mu_tr, "-")
      Z_te_c <- sweep(Z_te, 2L, mu_tr, "-")

      sv0 <- svd(Z_tr_c)
      r_sub <- min(K + 1L, ncol(sv0$u))
      lab <- .vi_kmeans_pp(sweep(sv0$u[, seq_len(r_sub), drop = FALSE], 2L, sv0$d[seq_len(r_sub)], "*"),
                           K, n_init = 6L, seed = as.integer((seed_val + K) %% 2147483647))
      cK <- matrix(0.0, nrow = K, ncol = p)
      pi_K <- numeric(K)
      for (k_i in seq_len(K)) {
        mk <- which(lab == k_i)
        pi_K[[k_i]] <- as.double(max(length(mk), 1L))
        cK[k_i, ] <- if (length(mk) >= 3L) colMeans(Z_tr[mk, , drop = FALSE]) else mu_tr
      }
      pi_K <- pi_K / sum(pi_K)
      log_pi <- log(pi_K)

      resK <- Z_tr - cK[lab, , drop = FALSE]
      svK <- svd(resK, nu = 0L, nv = 1L)
      vK <- svK$v[, 1L]
      zK_tr <- as.double(resK %*% vK)
      zK_sd <- max(.amd_v43_np_std0(zK_tr), 1e-8)
      mp_k <- (1.0 + sqrt(as.double(p) / as.double(length(tr))))^2
      has_bK <- ((svK$d[[1L]]^2) / max(length(tr) - 1L, 1L)) > (1.25 * mp_k * mean(apply(resK, 2L, stats::var)))
      bK <- if (has_bK) as.double(crossprod(zK_tr / zK_sd, resK)) / length(tr) else numeric(p)
      varK <- pmax(colMeans((resK - outer(zK_tr / zK_sd, bK))^2), 0.05)

      r_max <- max(1L, min((K - 1L) + (if (has_bK) 1L else 0L), 3L, p - 2L))
      V_all <- t(sv0$v[, seq_len(r_max), drop = FALSE])
      Z0_tr_all <- tcrossprod(Z_tr_c, V_all)
      Z0_sd_all <- pmax(apply(Z0_tr_all, 2L, .amd_v43_np_std0), 1e-8)
      Z0_tr_n_all <- sweep(Z0_tr_all, 2L, Z0_sd_all, "/")
      B_all <- crossprod(Z0_tr_n_all, Z_tr_c) / length(tr)
      tot0_te <- tcrossprod(Z_te_c, V_all)

      for (d_null in sort(unique(c(0L, 1L, r_max)))) {
        dk <- as.character(d_null)
        if (d_null == 0L) {
          var_d <- pmax(colMeans(Z_tr_c * Z_tr_c), 0.05)
          pred_d <- matrix(rep(mu_tr, each = nrow(Z_te)), nrow = nrow(Z_te), ncol = p)
        } else {
          B_d <- B_all[seq_len(d_null), , drop = FALSE]
          var_d <- pmax(colMeans((Z_tr_c - Z0_tr_n_all[, seq_len(d_null), drop = FALSE] %*% B_d)^2), 0.05)
          pred_d <- matrix(rep(mu_tr, each = nrow(Z_te)), nrow = nrow(Z_te), ncol = p)
          for (r_i in seq_len(d_null)) {
            vr <- V_all[r_i, ]
            zr_loo <- (tot0_te[, r_i] - sweep(Z_te_c, 2L, vr, "*")) / Z0_sd_all[[r_i]]
            pred_d <- pred_d + sweep(zr_loo, 2L, B_d[r_i, ], "*")
          }
        }
        var_mat <- matrix(rep(var_d, each = nrow(Z_te)), nrow = nrow(Z_te), ncol = p)
        ll_d <- colSums(-0.5 * (log(2.0 * pi * var_mat) + ((Z_te - pred_d)^2) / var_mat))
        ll0_env[[dk]] <- if (is.null(ll0_env[[dk]])) ll_d else (ll0_env[[dk]] + ll_d)
        ll0_n[[dk]] <- (if (is.null(ll0_n[[dk]])) 0L else ll0_n[[dk]]) + length(te)
      }

      n_te <- nrow(Z_te)
      ll_k <- array(0.0, dim = c(n_te, K, p))
      varK_mat <- matrix(rep(varK, each = n_te), nrow = n_te, ncol = p)
      for (k_i in seq_len(K)) {
        rk <- sweep(Z_te, 2L, cK[k_i, ], "-")
        tot_rk <- as.double(rk %*% vK)
        z_loo <- (tot_rk - sweep(rk, 2L, vK, "*")) / zK_sd
        pred_k <- sweep(sweep(z_loo, 2L, bK, "*"), 2L, cK[k_i, ], "+")
        ll_k[, k_i, ] <- -0.5 * (log(2.0 * pi * varK_mat) + ((Z_te - pred_k)^2) / varK_mat)
      }
      tot_k <- sweep(apply(ll_k, c(1L, 2L), sum), 2L, log_pi, "+")
      for (j_col in seq_len(p)) {
        loo_j <- tot_k - ll_k[, , j_col]
        mx_w <- apply(loo_j, 1L, max)
        log_w <- loo_j - (mx_w + log(rowSums(exp(loo_j - mx_w))))
        term_j <- log_w + ll_k[, , j_col]
        mx_t <- apply(term_j, 1L, max)
        llK_fold_sum[[j_col]] <- llK_fold_sum[[j_col]] + sum(mx_t + log(rowSums(exp(term_j - mx_t))))
      }
    }

    # Only null alternatives scored on every held-out observation of both folds
    # may enter the comparison with the mixture (equal coverage).
    full_cov <- vapply(names(ll0_env), function(dk) identical(as.integer(ll0_n[[dk]]), as.integer(n)), logical(1L))
    ll0_mat <- do.call(rbind, ll0_env[full_cov])
    ll0_best_col <- apply(ll0_mat, 2L, max)
    oof_gain_K <- llK_fold_sum - ll0_best_col
    proper_sum <- sum(pmax(oof_gain_K, -1.5))
    if (proper_sum > best_block_tot) {
      best_block_tot <- proper_sum
      best_oof_gain <- oof_gain_K
    }
  }

  has_vec <- function(lst, v) any(vapply(lst, function(u) identical(as.integer(u), as.integer(v)), logical(1L)))
  proposals <- list()
  max_g <- max(best_oof_gain)
  thr_ladder <- if (max_g < 9.0) c(1.40, 0.30, -0.35) else c(max(3.60, 0.065 * max_g), 1.80, 0.35)
  for (thr in thr_ladder) {
    idx <- which(best_oof_gain > thr)
    if (length(idx) >= min_size) {
      cand <- sort.int(cols_arr[idx])
      if (!has_vec(proposals, cand)) proposals[[length(proposals) + 1L]] <- cand
    }
  }
  if (length(proposals) == 0L) {
    k_top <- min(max(6L, min_size, p %/% 2L), p)
    top_idx <- order(best_oof_gain, decreasing = TRUE)[seq_len(k_top)]
    proposals[[1L]] <- sort.int(cols_arr[top_idx])
  }
  full_sorted <- sort.int(cols_arr)
  if (identical(discovery_scale, "linear")) {
    keep <- proposals[seq_len(min(2L, length(proposals)))]
    if (!has_vec(keep, full_sorted)) keep[[length(keep) + 1L]] <- full_sorted
    return(keep)
  }
  if (length(full_sorted) <= 10L && !has_vec(proposals, full_sorted)) {
    proposals[[length(proposals) + 1L]] <- full_sorted
  }
  proposals[seq_len(min(3L, length(proposals)))]
}
