# Pure-R Streaming Adaptive-Fuzzifier AMD Curve & 54-Feature Trajectory Extractor (v4.3.0)
# Implements Proposition 1 / Design Rule 1 (CZZ 4-index U-statistic bulk dimension + BBP/TW m*),
# Proposition 2 / Remark 1 (winsorized centered Haar-Stiefel Gaussian null reference),
# Heuristic Boundary 1 / Remark 2 (size-variable FCMA minority companion channel),
# Theta(N D c) per-pass Bachem-Lucic-Krause coreset + chunked Bezdek streaming refinement,
# and 1D/2D out-of-sample minimax saddle-bridge descriptors in 100% base R.

.amd_v43_default_extractor_config <- function() {
  list(
    c_min = 2L,
    c_max = 16L,
    d0_stiffness = 4.0,
    kappa_noise = 0.85,
    spike_cap_mult = 2.5,
    sph_lo = 0.50,
    sph_hi = 0.85,
    winsor_eps = 1e-3,
    winsor_k = 5L,
    winsor_iota = 1.60,
    pi_adm = 0.004,
    max_reseed_adm = 2L,
    greedy_d2 = TRUE,
    huber_block_c_q = 0.99,
    coreset_size = 2400L,
    win_size = 1200L,
    ref_size = 360L,
    n_starts_main = 10L,
    max_iter_main = 180L,
    n_starts_null = 4L,
    max_iter_null = 90L,
    n_null_draws = 7L,
    refine_iters = 6L
  )
}

.amd_v43_resolve_cfg <- function(cfg = NULL) {
  defs <- .amd_v43_default_extractor_config()
  if (is.null(cfg)) return(defs)
  if (!is.list(cfg)) stop("cfg must be NULL or a named list.", call. = FALSE)
  nms <- names(cfg)
  if (length(cfg) > 0L && (is.null(nms) || any(!nzchar(nms)))) {
    stop("cfg must be a named list.", call. = FALSE)
  }
  unknown <- setdiff(nms, names(defs))
  if (length(unknown) > 0L) {
    stop("Unknown extractor config fields: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  out <- utils::modifyList(defs, cfg)
  num_fields <- setdiff(names(defs), "greedy_d2")
  for (fn in num_fields) {
    val <- out[[fn]]
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      stop(sprintf("cfg$%s must be a single finite number.", fn), call. = FALSE)
    }
  }
  out$c_min <- as.integer(out$c_min)
  out$c_max <- as.integer(out$c_max)
  if (out$c_min < 2L || out$c_max < out$c_min) {
    stop("cfg$c_min must be >= 2 and cfg$c_max >= cfg$c_min.", call. = FALSE)
  }
  if (out$d0_stiffness <= 0.0 || out$kappa_noise <= 0.0) {
    stop("cfg$d0_stiffness and cfg$kappa_noise must be strictly positive.", call. = FALSE)
  }
  out
}

.amd_v43_derive_seed <- function(seed, offset = 0.0) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 1.0) {
    stop("seed must be a finite positive integer >= 1.", call. = FALSE)
  }
  s <- floor(as.double(seed)) + floor(as.double(offset))
  as.integer(((s - 1.0) %% 2147483646.0) + 1.0)
}

.amd_v43_sample_prob <- function(n, size, replace = TRUE, prob = NULL) {
  n <- as.integer(n); size <- as.integer(size)
  if (size <= 0L) return(integer(0L))
  if (is.null(prob)) {
    return(sample.int(n, size = size, replace = replace))
  }
  p_clean <- pmax(as.double(prob), 0.0)
  p_sum <- sum(p_clean)
  if (!is.finite(p_sum) || p_sum <= 1e-300) {
    return(sample.int(n, size = size, replace = replace))
  }
  p_norm <- p_clean / p_sum
  if (isTRUE(replace)) {
    cdf <- pmin(cumsum(p_norm), 1.0)
    cdf[[n]] <- 1.0
    u <- stats::runif(size)
    idx <- findInterval(u, cdf, rightmost.closed = FALSE) + 1L
    return(pmin(pmax(as.integer(idx), 1L), n))
  }
  nnz <- sum(p_norm > 0.0)
  size_eff <- min(size, nnz)
  if (size_eff <= 0L) return(sample.int(n, size = min(size, n), replace = FALSE))
  if (size_eff == 1L) {
    cdf <- pmin(cumsum(p_norm), 1.0)
    cdf[[n]] <- 1.0
    u <- stats::runif(1L)
    return(min(max(as.integer(findInterval(u, cdf, rightmost.closed = FALSE) + 1L), 1L), n))
  }
  # Efraimidis-Spirakis / Gumbel-top-k weighted sampling without replacement in natural index order
  u <- pmax(stats::runif(n), 1e-300)
  keys <- ifelse(p_norm > 0.0, log(u) / p_norm, -Inf)
  order(keys, decreasing = TRUE)[seq_len(size_eff)]
}

.amd_v43_build_similarity_canonical_frame <- function(X_win, X_full = NULL, mu = NULL, rms = NULL, chunk_size = 25000L) {
  d <- ncol(X_win)
  E <- matrix(0.0, nrow = d, ncol = d)
  r <- 0L

  # Norm-guarded Modified Gram-Schmidt: skip near-collinear early rows by
  # requiring ||v_piv|| >= 0.5 * max_j ||v_j|| among remaining residuals, while
  # breaking ties deterministically by earliest row index. Residual Euclidean
  # norms are exact O(D) invariants and prevent O(1 / ||v||) rounding blow-up.
  extract_pivoted_basis <- function(M, ref_max_r2) {
    R_mat <- M
    while (r < d) {
      if (r > 0L) {
        E_cur <- E[, seq_len(r), drop = FALSE]
        R_mat <- R_mat - (R_mat %*% E_cur) %*% t(E_cur)
        R_mat <- R_mat - (R_mat %*% E_cur) %*% t(E_cur)
      }
      r2 <- rowSums(R_mat * R_mat)
      max_r2 <- max(r2)
      if (!is.finite(max_r2) || max_r2 <= 1e-20 * max(ref_max_r2, 1e-300)) break
      elig <- which(r2 >= 0.25 * max_r2)
      piv <- elig[[1L]]
      v <- R_mat[piv, ]
      if (r > 0L) {
        E_cur <- E[, seq_len(r), drop = FALSE]
        v <- v - as.double(E_cur %*% as.double(crossprod(E_cur, v)))
        v <- v - as.double(E_cur %*% as.double(crossprod(E_cur, v)))
      }
      nv <- sqrt(sum(v * v))
      if (nv <= 1e-12 * sqrt(max(ref_max_r2, 1e-300))) break
      r <<- r + 1L
      E[, r] <<- v / nv
    }
  }

  init_r2 <- max(rowSums(X_win * X_win))
  if (is.finite(init_r2) && init_r2 > 0.0) {
    extract_pivoted_basis(X_win, init_r2)
  }

  if (r < d && !is.null(X_full) && !is.null(mu) && !is.null(rms) && nrow(X_full) > nrow(X_win)) {
    n_f <- nrow(X_full)
    starts <- seq.int(1L, n_f, by = chunk_size)
    for (st in starts) {
      if (r >= d) break
      en <- min(n_f, st + chunk_size - 1L)
      blk <- .amd_v43_standardize_matrix(X_full[st:en, , drop = FALSE], mu, rms)
      blk_r2 <- max(init_r2, max(rowSums(blk * blk)))
      if (is.finite(blk_r2) && blk_r2 > 0.0) {
        extract_pivoted_basis(blk, blk_r2)
      }
    }
  }

  list(E = E[, seq_len(r), drop = FALSE], r = as.integer(r), d = as.integer(d))
}

.amd_v43_project_canonical_frame <- function(M, frame) {
  if (is.null(frame)) return(M)
  d <- frame$d
  r <- frame$r
  if (r == 0L) return(matrix(0.0, nrow = nrow(M), ncol = d))
  proj <- M %*% frame$E
  if (r == d) return(proj)
  out <- matrix(0.0, nrow = nrow(M), ncol = d)
  out[, seq_len(r)] <- proj
  out
}

.amd_v43_gauss_legendre <- function(m) {
  m <- as.integer(m)
  if (m == 1L) return(list(x = 0.0, w = 2.0))
  if (m <= 64L) {
    k <- seq_len(m - 1L)
    b <- k / sqrt(4.0 * k * k - 1.0)
    J <- matrix(0.0, nrow = m, ncol = m)
    J[cbind(k, k + 1L)] <- b
    J[cbind(k + 1L, k)] <- b
    eig <- eigen(J, symmetric = TRUE)
    ord <- order(eig$values)
    x <- eig$values[ord]
    w <- 2.0 * (eig$vectors[1L, ord]^2)
    return(list(x = x, w = w))
  }
  # O(m^2) vectorized Tricomi-Newton-Bonnet rule for large m (e.g. m = 257..4097),
  # avoiding O(m^3) dense eigendecomposition (~3000x faster at m = 4097, exact to 1e-15)
  n_half <- (m + 1L) %/% 2L
  k_idx <- seq_len(n_half)
  mf <- as.double(m)
  theta <- ((4.0 * k_idx - 1.0) / (4.0 * mf + 2.0)) * pi
  x <- (1.0 - (mf - 1.0) / (8.0 * mf^3) - (1.0 / (384.0 * mf^4)) * (39.0 - 28.0 / (sin(theta)^2))) * cos(theta)
  if (m %% 2L == 1L) x[[n_half]] <- 0.0

  for (it in 1:6) {
    p_prev <- rep(1.0, n_half)
    p_cur <- x
    for (j in 2:m) {
      jf <- as.double(j)
      p_next <- ((2.0 * jf - 1.0) * x * p_cur - (jf - 1.0) * p_prev) / jf
      p_prev <- p_cur
      p_cur <- p_next
    }
    dp <- mf * (x * p_cur - p_prev) / (x * x - 1.0)
    dx <- p_cur / dp
    x <- x - dx
    if (m %% 2L == 1L) x[[n_half]] <- 0.0
    if (max(abs(dx)) <= 1e-15) break
  }
  w_half <- 2.0 / ((1.0 - x * x) * (dp * dp))
  if (m %% 2L == 1L) {
    idx_pos <- seq_len(n_half - 1L)
    x_full <- c(-x[idx_pos], 0.0, rev(x[idx_pos]))
    w_full <- c(w_half[idx_pos], w_half[[n_half]], rev(w_half[idx_pos]))
  } else {
    x_full <- c(-x, rev(x))
    w_full <- c(w_half, rev(w_half))
  }
  list(x = x_full, w = w_full)
}

.amd_v43_mp_env <- new.env(parent = emptyenv())

.amd_v43_mp_median_fast <- function(g) {
  if (g <= 1e-4) return(1.0)
  if (is.null(.amd_v43_mp_env$g_grid)) {
    gl <- .amd_v43_gauss_legendre(128L)
    g_grid <- exp(seq(log(1e-4), log(1.0), length.out = 160L))
    meds <- numeric(160L)
    for (i in seq_along(g_grid)) {
      gi <- g_grid[[i]]
      a <- (1.0 - sqrt(gi))^2
      b <- (1.0 + sqrt(gi))^2
      half <- 0.5 * (b - a)
      mid <- 0.5 * (b + a)
      x <- mid + half * gl$x
      dens <- sqrt(pmax((b - x) * (x - a), 0.0)) / pmax(x, 1e-15)
      wd <- half * gl$w * dens
      cdf <- cumsum(wd) / max(sum(wd), 1e-30)
      meds[[i]] <- stats::approx(cdf, x, xout = 0.5, ties = "ordered", rule = 2)$y
    }
    .amd_v43_mp_env$g_grid <- g_grid
    .amd_v43_mp_env$med_grid <- meds
  }
  if (g <= 1.0) {
    return(stats::approx(.amd_v43_mp_env$g_grid, .amd_v43_mp_env$med_grid, xout = g, rule = 2)$y)
  }
  g * stats::approx(.amd_v43_mp_env$g_grid, .amd_v43_mp_env$med_grid, xout = 1.0 / g, rule = 2)$y
}

.amd_v43_czz_participation_ratio <- function(X) {
  n <- nrow(X)
  d <- ncol(X)
  X1 <- sweep(X, 2L, X[1L, ], "-")
  Xc <- sweep(X1, 2L, colMeans(X1), "-")
  G <- tcrossprod(Xc)
  if (n < 5L) {
    ev <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
    ev <- ev[ev > 1e-12 * max(max(ev), 1e-30)]
    if (length(ev) == 0L) return(1.0)
    return((sum(ev)^2) / max(sum(ev * ev), 1e-30))
  }
  quad_sums <- function(M) {
    A2 <- sum(M * M)
    r <- rowSums(M)
    A3 <- sum(r * r) - A2
    s <- sum(r)
    c(A2 = A2, A3 = A3, A4 = s * s - 2.0 * A2 - 4.0 * A3)
  }
  nf <- as.double(n)
  P2 <- nf * (nf - 1.0)
  P3 <- P2 * (nf - 2.0)
  P4 <- P3 * (nf - 3.0)

  G_off <- G
  diag(G_off) <- 0.0
  qs_g <- quad_sums(G_off)
  T2 <- qs_g[["A2"]] / P2 - 2.0 * qs_g[["A3"]] / P3 + qs_g[["A4"]] / P4

  g_diag <- diag(G)
  Dm <- pmax(outer(g_diag, g_diag, "+") - 2.0 * G, 0.0)
  diag(Dm) <- 0.0
  qs_d <- quad_sums(Dm)
  T1_sq <- qs_d[["A4"]] / (4.0 * P4)

  if (T2 <= 1e-18 || T1_sq <= 1e-18) {
    ev <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
    ev <- ev[ev > 1e-12 * max(max(ev), 1e-30)]
    if (length(ev) == 0L) return(1.0)
    return((sum(ev)^2) / max(sum(ev * ev), 1e-30))
  }
  .amd_v43_clip(T1_sq / T2, 1.0, as.double(max(d, 1L)))
}

.amd_v43_robust_radial_winsorize <- function(X, eps = 1e-3, k = 5L, iota_max = 1.60) {
  n <- nrow(X)
  X1 <- sweep(X, 2L, X[1L, ], "-")
  Xc <- sweep(X1, 2L, colMeans(X1), "-")
  k_use <- min(max(2L, as.integer(floor(0.006 * n))), max(2L, as.integer(k)))
  if (n <= k_use + 2L) return(Xc)
  G <- tcrossprod(Xc)
  g <- pmax(diag(G), 0.0)
  med_g <- stats::median(g)
  if (med_g <= 1e-24) return(Xc)

  nu <- max(1.0, .amd_v43_czz_participation_ratio(Xc))
  q_hi <- stats::qchisq(1.0 - eps, df = nu)
  q_med <- max(stats::qchisq(0.5, df = nu), 1e-12)
  tau2 <- med_g * (q_hi / q_med)

  D2 <- pmax(outer(g, g, "+") - 2.0 * G, 0.0)
  diag(D2) <- Inf
  rk_sq <- apply(D2, 1L, function(row) sort.int(row, partial = k_use)[[k_use]])
  rk <- sqrt(pmax(rk_sq, 0.0))
  med_rk <- max(stats::median(rk), 1e-18)
  iota <- rk / med_rk

  shrink_mask <- (g > tau2) & (iota > iota_max)
  if (!any(shrink_mask)) return(Xc)
  scales <- rep(1.0, n)
  scales[shrink_mask] <- sqrt(tau2 / pmax(g[shrink_mask], 1e-24))
  Xc * scales
}

#' Compute Spectral Bulk Participation Dimension and Adaptive Fuzzifier m*
#'
#' Evaluates Design Rule 1 of `AMD Reader v4.3.0`: Satterthwaite and
#' isolation-guarded radial winsorization, Gavish--Donoho / BBP iterative spike
#' deflation, fourth-order 4-index U-statistic / Chen--Zhang--Zhong bulk
#' participation dimension \eqn{D_{\mathrm{bulk}}}, smooth sphericity blending,
#' and the closed-form BBP / Tracy--Widom adaptive fuzzifier
#' \eqn{m^\star(D_{\mathrm{bulk}}, n_{\mathrm{win}}) \in (1, 2]}.
#'
#' @param X Numeric matrix or data frame (`n` observations in rows, `d`
#'   variables in columns). If `n > win_size`, an unweighted uniform window of
#'   `win_size` rows is sampled deterministically using `seed`.
#' @param win_size Integer uniform window cap (default `1200L`).
#' @param seed Positive integer seed used only when `nrow(X) > win_size`
#'   (caller's RNG state is preserved).
#' @param cfg Optional list overriding `.amd_v43_default_extractor_config()`.
#' @param block_id Optional vector of length `nrow(X)` identifying correlated
#'   observation blocks (for example individuals with repeated measures, genetic
#'   families or batches). It never changes the primary result; when supplied,
#'   a `block_sensitivity` component reports how much `m_star` would change if
#'   the number of independent units, rather than the number of rows, were used
#'   in the finite-sample noise edge, and `m_star` / `d_bulk` recomputed on the
#'   matrix of block means (when there are at least five blocks).
#' @param n_effective Optional single number (at least 2) giving an assumed
#'   effective number of independent observations, used only for the
#'   `block_sensitivity` diagnostic. If `block_id` is supplied and `n_effective`
#'   is `NULL`, the number of unique blocks is used.
#'
#' @details
#' The calculation treats every row as an independent observation when it
#' evaluates the random-noise edge of the spectrum. For stacked repeated
#' measures this understates finite-sample noise; `block_id` and `n_effective`
#' quantify the consequence without altering the default behaviour.
#'
#' @return Named list containing `d_eff_total`, `d_bulk_raw_deflated`,
#'   `sphericity_sb`, `sphericity_weight`, `d_bulk`, `n_spikes`, `gamma_win`,
#'   `p_bbp`, `p_noise`, `p_star`, and `m_star`. When `block_id` or
#'   `n_effective` is supplied, a further component `block_sensitivity` is
#'   added.
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(200 * 25), nrow = 200, ncol = 25)
#' spec <- compute_adaptive_fuzzifier(X)
#' spec$m_star
#' @export
compute_adaptive_fuzzifier <- function(X, win_size = 1200L, seed = 2026L, cfg = NULL,
                                       block_id = NULL, n_effective = NULL) {
  .preserve_caller_rng({
    X <- as.matrix(X)
    if (!is.numeric(X) || any(!is.finite(X))) {
      stop("X must be a finite numeric matrix or data frame.", call. = FALSE)
    }
    storage.mode(X) <- "double"
    if (nrow(X) < 5L || ncol(X) < 1L) {
      stop("X must have at least 5 rows and 1 column.", call. = FALSE)
    }
    if (!is.null(block_id) && length(block_id) != nrow(X)) {
      stop("block_id must have one entry per row of X.", call. = FALSE)
    }
    if (!is.null(block_id) && anyNA(block_id)) {
      stop("block_id must not contain missing values.", call. = FALSE)
    }
    if (!is.null(n_effective) &&
        (length(n_effective) != 1L || !is.numeric(n_effective) ||
         !is.finite(n_effective) || n_effective < 2)) {
      stop("n_effective must be one finite number >= 2.", call. = FALSE)
    }
    cfg <- .amd_v43_resolve_cfg(cfg)
    win_size <- as.integer(win_size)
    seed_use <- .amd_v43_derive_seed(seed, 0.0)
    if (nrow(X) > win_size) {
      st <- .amd_v43_streaming_mean_and_rms(X)
      idx <- .amd_with_seed(seed_use, sort.int(sample.int(nrow(X), size = win_size, replace = FALSE)))
      X_win <- .amd_v43_standardize_matrix(X[idx, , drop = FALSE], st$mu, st$rms)
    } else {
      st <- .amd_v43_streaming_mean_and_rms(X)
      X_win <- .amd_v43_standardize_matrix(X, st$mu, st$rms)
    }
    out <- .amd_v43_compute_bulk_and_mstar(X_win, cfg = cfg)
    if (!is.null(block_id) || !is.null(n_effective)) {
      out$block_sensitivity <- .amd_v43_block_sensitivity(
        X, out, n_win = nrow(X_win), block_id = block_id,
        n_effective = n_effective, win_size = win_size, seed = seed, cfg = cfg
      )
    }
    out
  })
}

# Closed-form m* for a given bulk dimension and sample size (same formulas as
# .amd_v43_compute_bulk_and_mstar(), isolated for sensitivity diagnostics).
.amd_v43_mstar_from_dbulk <- function(d_bulk, n, cfg) {
  gamma <- d_bulk / as.double(n)
  p_bbp <- d_bulk / (cfg$d0_stiffness * (1.0 + gamma))
  eta_tw <- ((1.0 + sqrt(gamma))^2) * (1.0 + (as.double(n)^(-2.0 / 3.0)))
  p_noise <- cfg$kappa_noise * d_bulk / (2.0 * eta_tw) - 1.0
  p_star <- max(1.0, min(p_bbp, p_noise))
  list(p_bbp = p_bbp, p_noise = p_noise, p_star = p_star,
       m_star = 1.0 + 1.0 / p_star)
}

.amd_v43_block_sensitivity <- function(X, primary, n_win, block_id, n_effective,
                                       win_size, seed, cfg) {
  n_rows <- nrow(X)
  blocks <- if (is.null(block_id)) NULL else as.character(block_id)
  n_blocks <- if (is.null(blocks)) NA_integer_ else length(unique(blocks))
  n_eff_used <- if (!is.null(n_effective)) {
    as.double(n_effective)
  } else {
    as.double(n_blocks)
  }
  n_eval <- max(2.0, min(n_eff_used, as.double(n_win)))
  at_neff <- .amd_v43_mstar_from_dbulk(primary$d_bulk, n_eval, cfg)
  out <- list(
    n_rows = n_rows,
    n_unique_blocks = n_blocks,
    n_effective_requested = n_eff_used,
    n_effective_used = n_eval,
    d_bulk_row_iid = primary$d_bulk,
    m_star_row_iid = primary$m_star,
    m_star_at_n_effective = at_neff$m_star,
    m_star_shift_at_n_effective = at_neff$m_star - primary$m_star,
    m_star_block_means = NA_real_,
    d_bulk_block_means = NA_real_,
    note = paste0(
      "Diagnostic only: the primary m_star treats every row as independent. ",
      "m_star_at_n_effective holds d_bulk fixed and evaluates the noise edge at ",
      "the stated effective sample size."
    )
  )
  if (!is.null(blocks) && n_blocks >= 5L) {
    sums <- rowsum(X, group = blocks, reorder = FALSE)
    counts <- as.double(table(factor(blocks, levels = unique(blocks))))
    block_means <- sums / counts
    bm <- tryCatch(
      compute_adaptive_fuzzifier(block_means, win_size = win_size, seed = seed, cfg = cfg),
      error = function(e) NULL
    )
    if (!is.null(bm)) {
      out$m_star_block_means <- bm$m_star
      out$d_bulk_block_means <- bm$d_bulk
    }
  }
  out
}

.amd_v43_compute_bulk_and_mstar <- function(X_win, cfg) {
  Xw <- .amd_v43_robust_radial_winsorize(X_win, eps = cfg$winsor_eps, k = cfg$winsor_k, iota_max = cfg$winsor_iota)
  n <- nrow(Xw)
  d <- ncol(Xw)
  Xc <- sweep(Xw, 2L, colMeans(Xw), "-")
  G <- tcrossprod(Xc)
  eig <- eigen(G, symmetric = TRUE)
  ev <- eig$values
  U <- eig$vectors
  ev_max <- max(ev[[1L]], 1e-30)
  pos <- ev[ev > 1e-10 * ev_max]
  if (length(pos) == 0L) pos <- 1.0

  d_tot <- .amd_v43_czz_participation_ratio(Xc)
  d_full <- min(d, max(n - 1L, 1L))
  d_b <- as.double(d_full)
  r <- 0L

  for (iter_s in seq_len(6L)) {
    if (length(pos) - r <= 3L) break
    g_cur <- d_b / as.double(n)
    mu_mp <- .amd_v43_mp_median_fast(g_cur)
    bulk_scale <- stats::median(pos[(r + 1L):length(pos)]) / max(mu_mp, 1e-12)
    edge <- bulk_scale * ((1.0 + sqrt(g_cur))^2) * (1.0 + (as.double(n)^(-2.0 / 3.0)))
    r_mp <- min(sum(pos > edge), as.integer(cfg$c_max) - 1L, max(0L, length(pos) - 3L))
    rho <- 2.0 * (1.0 + g_cur) / ((1.0 + sqrt(g_cur))^2)
    r_new <- 0L
    if (r_mp >= 1L) {
      for (k_i in seq_len(r_mp)) {
        if (pos[[k_i]] >= rho * pos[[k_i + 1L]]) r_new <- k_i
      }
    }
    if (r_new > 0L) {
      U_sp <- U[, seq_len(r_new), drop = FALSE]
      Xd <- Xc - U_sp %*% crossprod(U_sp, Xc)
      d_b <- .amd_v43_czz_participation_ratio(Xd)
    } else {
      d_b <- d_tot
    }
    if (r_new == r) break
    r <- r_new
  }

  s_b <- d_b / max(as.double(d_full - r), 1.0)
  w_sph <- .amd_v43_clip((s_b - cfg$sph_lo) / max(cfg$sph_hi - cfg$sph_lo, 1e-9), 0.0, 1.0)
  d_bulk <- min(as.double(d), d_tot + w_sph * ((d_b + as.double(r)) - d_tot))
  d_bulk <- .amd_v43_clip(d_bulk, 1.0, as.double(max(d, 1L)))

  gamma <- d_bulk / as.double(n)
  p_bbp <- d_bulk / (cfg$d0_stiffness * (1.0 + gamma))
  eta_tw <- ((1.0 + sqrt(gamma))^2) * (1.0 + (as.double(n)^(-2.0 / 3.0)))
  p_noise <- cfg$kappa_noise * d_bulk / (2.0 * eta_tw) - 1.0
  p_star <- max(1.0, min(p_bbp, p_noise))
  m_star <- 1.0 + 1.0 / p_star
  if (!is.finite(p_star) || !is.finite(m_star) || m_star <= 1.0 || m_star > 2.0) {
    stop("Computed adaptive fuzzifier m_star is non-finite or outside (1, 2].", call. = FALSE)
  }

  list(
    d_eff_total = as.double(d_tot),
    d_bulk_raw_deflated = as.double(d_b),
    sphericity_sb = as.double(s_b),
    sphericity_weight = as.double(w_sph),
    d_bulk = as.double(d_bulk),
    n_spikes = as.integer(r),
    gamma_win = as.double(gamma),
    p_bbp = as.double(p_bbp),
    p_noise = as.double(p_noise),
    p_star = as.double(p_star),
    m_star = as.double(m_star)
  )
}

.amd_v43_conditional_gaussian_null_draw <- function(s_vals, n_rows, spike_cap_sv = NULL, n_spikes = 0L) {
  s_use <- as.double(s_vals)
  if (!is.null(spike_cap_sv) && n_spikes > 0L) {
    k_cap <- min(as.integer(n_spikes), length(s_use))
    s_use[seq_len(k_cap)] <- pmin(s_use[seq_len(k_cap)], spike_cap_sv)
  }
  r <- length(s_use)
  A <- matrix(stats::rnorm(n_rows * r), nrow = n_rows, ncol = r)
  A <- sweep(A, 2L, colMeans(A), "-")
  qr_a <- qr(A)
  H <- qr.Q(qr_a)
  r_diag <- diag(qr.R(qr_a))
  signs <- ifelse(r_diag < 0.0, -1.0, 1.0)
  H <- sweep(H, 2L, signs, "*")
  Z <- sweep(H, 2L, s_use, "*")
  Z <- sweep(Z, 2L, colMeans(Z), "-")
  z_rms <- sqrt(max(mean(rowSums(Z * Z)), 1e-18))
  Z / z_rms
}

.amd_v43_col_raw_dx <- function(M, x_ref, col_huge = NULL) {
  if (is.null(col_huge) || !any(col_huge)) {
    return(sweep(M, 2L, x_ref, "-"))
  }
  out <- matrix(0.0, nrow = nrow(M), ncol = ncol(M))
  reg <- which(!col_huge)
  if (length(reg) > 0L) {
    out[, reg] <- sweep(M[, reg, drop = FALSE], 2L, x_ref[reg], "-")
  }
  hg <- which(col_huge)
  if (length(hg) > 0L) {
    out[, hg] <- sweep(0.5 * M[, hg, drop = FALSE], 2L, 0.5 * x_ref[hg], "-")
  }
  out
}

.amd_v43_center_matrix <- function(M, mu) {
  mode <- attr(mu, "norm_mode", exact = TRUE)
  if (identical(mode, "fast")) {
    xr <- attr(mu, "x_ref", exact = TRUE)
    ch <- attr(mu, "col_huge", exact = TRUE)
    dm <- attr(mu, "delta_mu", exact = TRUE)
    return(sweep(.amd_v43_col_raw_dx(M, xr, ch), 2L, dm, "-"))
  }
  if (identical(mode, "factored")) {
    xr <- attr(mu, "x_ref", exact = TRUE)
    ch <- attr(mu, "col_huge", exact = TRUE)
    act <- attr(mu, "act", exact = TRUE)
    s1 <- attr(mu, "s1", exact = TRUE)
    s2 <- attr(mu, "s2", exact = TRUE)
    ub <- attr(mu, "u_bar", exact = TRUE)
    w1 <- attr(mu, "w1", exact = TRUE)
    w2 <- attr(mu, "w2", exact = TRUE)
    e_hi <- attr(mu, "e_hi", exact = TRUE)
    e_lo <- attr(mu, "e_lo", exact = TRUE)
    rdx <- .amd_v43_col_raw_dx(M, xr, ch)
    out <- matrix(0.0, nrow = nrow(M), ncol = ncol(M))
    if (length(act) > 0L) {
      u_act <- sweep(sweep(rdx[, act, drop = FALSE], 2L, s1[act], "*"), 2L, s2[act], "*")
      c_act <- sweep(u_act, 2L, ub[act], "-")
      rel_c <- sweep(sweep(c_act, 2L, w1[act], "*"), 2L, w2[act], "*")
      out[, act] <- (rel_c * (2.0^e_hi)) * (2.0^e_lo)
    }
    return(out)
  }
  sweep(M, 2L, mu, "-")
}

.amd_v43_standardize_matrix <- function(M, mu, rms) {
  mode <- attr(mu, "norm_mode", exact = TRUE)
  if (identical(mode, "factored")) {
    xr <- attr(mu, "x_ref", exact = TRUE)
    ch <- attr(mu, "col_huge", exact = TRUE)
    act <- attr(mu, "act", exact = TRUE)
    s1 <- attr(mu, "s1", exact = TRUE)
    s2 <- attr(mu, "s2", exact = TRUE)
    ub <- attr(mu, "u_bar", exact = TRUE)
    w1 <- attr(mu, "w1", exact = TRUE)
    w2 <- attr(mu, "w2", exact = TRUE)
    rms_o1 <- attr(rms, "rms_o1", exact = TRUE)
    rdx <- .amd_v43_col_raw_dx(M, xr, ch)
    out <- matrix(0.0, nrow = nrow(M), ncol = ncol(M))
    if (length(act) > 0L) {
      u_act <- sweep(sweep(rdx[, act, drop = FALSE], 2L, s1[act], "*"), 2L, s2[act], "*")
      c_act <- sweep(u_act, 2L, ub[act], "-")
      out[, act] <- sweep(sweep(c_act / rms_o1, 2L, w1[act], "*"), 2L, w2[act], "*")
    }
    return(out)
  }
  .amd_v43_center_matrix(M, mu) / as.double(rms)
}

.amd_v43_streaming_mean_and_rms <- function(X, chunk_size = 25000L) {
  n <- nrow(X)
  d <- ncol(X)
  starts <- seq.int(1L, n, by = chunk_size)

  # 1. Per-column raw amplitude check (guards against +/-double.xmax difference overflow
  #    without coupling large constant columns to small variable columns).
  col_raw_max <- numeric(d)
  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    blk_abs <- abs(X[st:en, , drop = FALSE])
    for (j in seq_len(d)) {
      mj <- max(blk_abs[, j])
      if (!is.finite(mj)) {
        stop("non-finite values encountered during streaming normalization.", call. = FALSE)
      }
      if (mj > col_raw_max[[j]]) col_raw_max[[j]] <- mj
    }
  }
  x_ref <- as.double(X[1L, ])
  col_huge <- (col_raw_max > 2.0^1020)

  # 2. Per-column variation amplitude around reference row x_ref:
  #    constant offsets (even +/-2^1023) cancel identically to 0 before scaling.
  max_rdx <- numeric(d)
  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    rdx <- abs(.amd_v43_col_raw_dx(X[st:en, , drop = FALSE], x_ref, col_huge))
    for (j in seq_len(d)) {
      mj <- max(rdx[, j])
      if (!is.finite(mj)) {
        stop("non-finite reference differences encountered during streaming normalization.", call. = FALSE)
      }
      if (mj > max_rdx[[j]]) max_rdx[[j]] <- mj
    }
  }
  act <- which(max_rdx > 0.0)
  if (length(act) == 0L) {
    stop("data has zero variation across all variables; modal trajectory and adaptive fuzzifier are undefined.", call. = FALSE)
  }

  fast_normal <- (!any(col_huge[act])) &&
    all(max_rdx[act] >= 2.0^(-900)) &&
    all(max_rdx[act] <= 2.0^900)

  if (fast_normal) {
    sum_dx <- numeric(d)
    for (st in starts) {
      en <- min(n, st + chunk_size - 1L)
      blk_dx <- .amd_v43_col_raw_dx(X[st:en, , drop = FALSE], x_ref, col_huge)
      sum_dx <- sum_dx + colSums(blk_dx)
    }
    delta_mu <- sum_dx / as.double(n)
    if (length(act) < d) delta_mu[-act] <- 0.0
    if (any(!is.finite(delta_mu))) {
      stop("non-finite centered mean encountered during streaming normalization.", call. = FALSE)
    }
    mu <- x_ref + delta_mu
    mu[!is.finite(mu)] <- x_ref[!is.finite(mu)]
    attr(mu, "norm_mode") <- "fast"
    attr(mu, "x_ref") <- x_ref
    attr(mu, "col_huge") <- col_huge
    attr(mu, "delta_mu") <- delta_mu

    max_abs <- 0.0
    for (st in starts) {
      en <- min(n, st + chunk_size - 1L)
      blk <- .amd_v43_center_matrix(X[st:en, , drop = FALSE], mu)
      mb <- max(abs(blk))
      if (!is.finite(mb)) {
        stop("non-finite centered coordinates encountered during streaming normalization.", call. = FALSE)
      }
      if (mb > max_abs) max_abs <- mb
    }
    if (max_abs <= 0.0) {
      stop("data has zero variation across all variables; modal trajectory and adaptive fuzzifier are undefined.", call. = FALSE)
    }
    exp2_shift <- max(-1020L, min(1020L, as.integer(floor(log2(max_abs)))))
    scale_pow2 <- 2.0^exp2_shift
    inv_scale <- 2.0^(-exp2_shift)

    sum_sq_scaled <- 0.0
    for (st in starts) {
      en <- min(n, st + chunk_size - 1L)
      blk_s <- .amd_v43_center_matrix(X[st:en, , drop = FALSE], mu) * inv_scale
      sum_sq_scaled <- sum_sq_scaled + sum(blk_s * blk_s)
    }
    rms <- scale_pow2 * sqrt(sum_sq_scaled / as.double(n))
    if (!is.finite(rms) || rms <= 0.0) {
      stop("non-finite or non-positive RMS encountered during streaming normalization.", call. = FALSE)
    }
    attr(rms, "log2_scale_shift") <- 0L
    return(list(mu = mu, rms = rms))
  }

  # 3. Full IEEE-754 range per-column power-of-two factored path (2^-1074 .. +/-double.xmax):
  #    each active column j is scaled into [-2, 2] via two normal powers of two s1[j], s2[j]
  #    before mean and RMS accumulation, preserving all 53 significand bits without underflow
  #    or overflow even when physical RMS < 2^-1074 or > double.xmax.
  ej <- integer(d)
  s1 <- rep(1.0, d)
  s2 <- rep(1.0, d)
  E_col <- integer(d)
  for (j in act) {
    e_val <- as.integer(floor(log2(max_rdx[[j]])))
    ej[[j]] <- e_val
    neg_e <- -e_val
    h1 <- as.integer(trunc(neg_e / 2.0))
    h2 <- as.integer(neg_e - h1)
    s1[[j]] <- 2.0^h1
    s2[[j]] <- 2.0^h2
    E_col[[j]] <- e_val + (if (col_huge[[j]]) 1L else 0L)
  }
  E_max <- max(E_col[act])
  w1 <- numeric(d)
  w2 <- numeric(d)
  for (j in act) {
    rel_e <- E_col[[j]] - E_max
    if (rel_e >= -1074L) {
      r1 <- as.integer(trunc(rel_e / 2.0))
      r2 <- as.integer(rel_e - r1)
      w1[[j]] <- 2.0^r1
      w2[[j]] <- 2.0^r2
    }
  }

  sum_u <- numeric(length(act))
  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    rdx <- .amd_v43_col_raw_dx(X[st:en, , drop = FALSE], x_ref, col_huge)
    u_act <- sweep(sweep(rdx[, act, drop = FALSE], 2L, s1[act], "*"), 2L, s2[act], "*")
    sum_u <- sum_u + colSums(u_act)
  }
  u_bar <- numeric(d)
  u_bar[act] <- sum_u / as.double(n)
  if (any(!is.finite(u_bar[act]))) {
    stop("non-finite factored mean encountered during streaming normalization.", call. = FALSE)
  }

  sum_sq_o1 <- 0.0
  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    rdx <- .amd_v43_col_raw_dx(X[st:en, , drop = FALSE], x_ref, col_huge)
    u_act <- sweep(sweep(rdx[, act, drop = FALSE], 2L, s1[act], "*"), 2L, s2[act], "*")
    c_act <- sweep(u_act, 2L, u_bar[act], "-")
    cs_act <- sweep(sweep(c_act, 2L, w1[act], "*"), 2L, w2[act], "*")
    sum_sq_o1 <- sum_sq_o1 + sum(cs_act * cs_act)
  }
  rms_o1 <- sqrt(sum_sq_o1 / as.double(n))
  if (!is.finite(rms_o1) || rms_o1 <= 0.0) {
    stop("non-finite or non-positive factored RMS encountered during streaming normalization.", call. = FALSE)
  }

  e_hi <- as.integer(trunc(E_max / 2.0))
  e_lo <- as.integer(E_max - e_hi)
  mu <- x_ref
  for (j in act) {
    d_phys <- ((u_bar[[j]] / s1[[j]]) / s2[[j]]) * (if (col_huge[[j]]) 2.0 else 1.0)
    cand_mu <- x_ref[[j]] + d_phys
    if (is.finite(cand_mu)) mu[[j]] <- cand_mu
  }
  attr(mu, "norm_mode") <- "factored"
  attr(mu, "x_ref") <- x_ref
  attr(mu, "col_huge") <- col_huge
  attr(mu, "act") <- act
  attr(mu, "s1") <- s1
  attr(mu, "s2") <- s2
  attr(mu, "u_bar") <- u_bar
  attr(mu, "w1") <- w1
  attr(mu, "w2") <- w2
  attr(mu, "e_hi") <- e_hi
  attr(mu, "e_lo") <- e_lo

  rms_phys <- (rms_o1 * (2.0^e_hi)) * (2.0^e_lo)
  rms <- if (is.finite(rms_phys) && rms_phys > 0.0) rms_phys else rms_o1
  attr(rms, "rms_o1") <- rms_o1
  attr(rms, "log2_scale_shift") <- as.integer(E_max)
  attr(rms, "rms_is_factored_mantissa") <- !(is.finite(rms_phys) && rms_phys > 0.0)
  list(mu = mu, rms = rms)
}

.amd_v43_row_max <- function(M) {
  nc <- ncol(M)
  mx <- M[, 1L]
  if (nc >= 2L) {
    for (j in 2:nc) mx <- pmax.int(mx, M[, j])
  }
  mx
}

.amd_v43_row_min <- function(M) {
  nc <- ncol(M)
  mn <- M[, 1L]
  if (nc >= 2L) {
    for (j in 2:nc) mn <- pmin.int(mn, M[, j])
  }
  mn
}

.amd_v43_hard_labels <- function(U, tie_tol = 1e-11) {
  mx <- .amd_v43_row_max(U)
  max.col(U >= (mx - tie_tol), ties.method = "first")
}

.amd_v43_col_max <- function(M) {
  nc <- ncol(M)
  out <- numeric(nc)
  for (j in seq_len(nc)) out[[j]] <- max(M[, j])
  out
}

.amd_v43_squared_distances <- function(A, B, a2 = NULL) {
  if (is.null(a2)) a2 <- rowSums(A * A)
  b2 <- rowSums(B * B)
  nr <- nrow(A)
  scale_ab <- a2 + rep(b2, each = nr)
  d2 <- scale_ab - 2.0 * tcrossprod(A, B)
  d2[d2 <= 1e-13 * scale_ab] <- 0.0
  d2
}

.amd_v43_memberships_and_obj <- function(dist2, p_star, m_star, sample_weights = NULL) {
  log_d2 <- log(dist2 + 1e-12)
  logits <- -p_star * log_d2
  max_l <- .amd_v43_row_max(logits)
  shifted <- logits - max_l
  exp_l <- exp(shifted)
  sum_exp <- rowSums(exp_l)
  U <- exp_l / sum_exp
  log_U <- shifted - log(sum_exp)

  log_um_d2 <- m_star * log_U + log(dist2 + 1e-30)
  max_j <- .amd_v43_row_max(log_um_d2)
  row_obj <- exp(max_j) * rowSums(exp(log_um_d2 - max_j))
  obj <- if (!is.null(sample_weights)) sum(sample_weights * row_obj) else mean(row_obj)
  list(U = U, log_um = m_star * log_U, obj = obj)
}

.amd_v43_n_min_admissible <- function(n_rows, c_val) {
  if (n_rows >= 6L * c_val) return(3L)
  if (n_rows >= 3L * c_val) return(2L)
  1L
}

.amd_v43_cluster_admissibility_mask <- function(lbl, c_val, n_rows, w_norm = NULL, pi_adm = 0.004) {
  n_min <- .amd_v43_n_min_admissible(n_rows, c_val)
  if (n_min <= 1L) return(rep(TRUE, c_val))
  counts <- tabulate(lbl, nbins = c_val)
  if (!is.null(w_norm)) {
    masses <- vapply(seq_len(c_val), function(g_i) sum(w_norm[lbl == g_i]), numeric(1L))
  } else {
    masses <- counts / max(as.double(n_rows), 1.0)
  }
  (counts >= n_min) & (masses >= pi_adm)
}

.amd_v43_kmeans_pp_init <- function(X_sub, c_val, sample_weights = NULL, greedy = TRUE) {
  n <- nrow(X_sub)
  d <- ncol(X_sub)
  V <- matrix(0.0, nrow = c_val, ncol = d)
  w_vec <- if (!is.null(sample_weights)) sample_weights / max(sum(sample_weights), 1e-300) else NULL
  i0 <- .amd_v43_sample_prob(n, size = 1L, replace = FALSE, prob = w_vec)
  V[1L, ] <- X_sub[i0, ]
  diff0 <- sweep(X_sub, 2L, V[1L, ], "-")
  min_d2 <- rowSums(diff0 * diff0)
  min_d2[[i0]] <- 0.0
  n_cand <- if (isTRUE(greedy)) (2L + as.integer(floor(log(max(c_val, 2L))))) else 1L

  if (c_val >= 2L) {
    for (k in 2:c_val) {
      w_prob <- if (!is.null(w_vec)) (min_d2 * w_vec) else min_d2
      tot <- sum(w_prob)
      if (tot <= 1e-18) {
        ik <- sample.int(n, size = 1L)
        ik2 <- sample.int(n, size = 1L)
        V[k, ] <- 0.97 * X_sub[ik, ] + 0.03 * X_sub[ik2, ]
        df <- sweep(X_sub, 2L, V[k, ], "-")
        min_d2 <- pmin(min_d2, rowSums(df * df))
        next
      }
      probs <- w_prob / tot
      if (n_cand <= 1L) {
        ik <- .amd_v43_sample_prob(n, size = 1L, replace = FALSE, prob = probs)
        V[k, ] <- X_sub[ik, ]
        df <- sweep(X_sub, 2L, V[k, ], "-")
        min_d2 <- pmin(min_d2, rowSums(df * df))
        min_d2[[ik]] <- 0.0
      } else {
        cand_idx <- .amd_v43_sample_prob(n, size = n_cand, replace = TRUE, prob = probs)
        cand_d2 <- .amd_v43_squared_distances(X_sub[cand_idx, , drop = FALSE], X_sub)
        min_mat <- matrix(rep(min_d2, each = n_cand), nrow = n_cand, ncol = n)
        new_min <- pmin(cand_d2, min_mat)
        dim(new_min) <- c(n_cand, n)
        pots <- if (!is.null(w_vec)) as.double(new_min %*% w_vec) else rowMeans(new_min)
        best_r <- which.min(pots)
        chosen_i <- cand_idx[[best_r]]
        V[k, ] <- X_sub[chosen_i, ]
        min_d2 <- new_min[best_r, ]
        min_d2[[chosen_i]] <- 0.0
      }
    }
  }
  V
}

.amd_v43_run_bezdek_loop <- function(X_sub, V_init, p_star, m_star, max_iter, tol, sample_weights, log_sw, x_norm2 = NULL) {
  V <- V_init
  nr <- nrow(X_sub)
  if (is.null(x_norm2)) x_norm2 <- rowSums(X_sub * X_sub)
  for (it in seq_len(max_iter)) {
    dist2 <- .amd_v43_squared_distances(X_sub, V, a2 = x_norm2)
    logits <- -p_star * log(dist2 + 1e-12)
    max_l <- .amd_v43_row_max(logits)
    shifted <- logits - max_l
    log_U <- shifted - log(rowSums(exp(shifted)))
    log_w <- if (!is.null(log_sw)) (m_star * log_U + log_sw) else (m_star * log_U)
    max_lw <- .amd_v43_col_max(log_w)
    W_col <- exp(log_w - rep(max_lw, each = nr))
    W_sum <- colSums(W_col)
    valid <- W_sum > 1e-300
    V_new <- V
    if (any(valid)) {
      V_new[valid, ] <- crossprod(W_col[, valid, drop = FALSE], X_sub) / W_sum[valid]
    }
    shift <- max(sqrt(rowSums((V_new - V)^2)))
    V <- V_new
    if (shift <= tol) break
  }
  dist2 <- .amd_v43_squared_distances(X_sub, V, a2 = x_norm2)
  mo <- .amd_v43_memberships_and_obj(dist2, p_star, m_star, sample_weights)
  list(V = V, U = mo$U, obj = mo$obj)
}

.amd_v43_fit_fcm_single_c <- function(X_sub, c_val, p_star, m_star, n_starts = 10L,
                                      max_iter = 180L, tol = 1e-6, seed = 1L,
                                      sample_weights = NULL, greedy_d2 = TRUE,
                                      use_admissibility_guard = TRUE,
                                      pi_adm = 0.004, max_reseed_adm = 2L) {
  .amd_with_seed(seed, {
    n_rows <- nrow(X_sub)
    x_norm2 <- rowSums(X_sub * X_sub)
    c_eff <- min(as.integer(c_val), n_rows)
    w_norm <- if (!is.null(sample_weights)) sample_weights / max(sum(sample_weights), 1e-300) else NULL
    log_sw <- if (!is.null(w_norm)) log(pmax(w_norm, 1e-300)) else NULL
    n_min <- .amd_v43_n_min_admissible(n_rows, c_val)

    best_unc_obj <- Inf; best_unc_V <- NULL; best_unc_U <- NULL
    best_adm_obj <- Inf; best_adm_V <- NULL; best_adm_U <- NULL
    adm_objs <- numeric(0L)
    unc_objs <- numeric(0L)

    for (s in seq_len(n_starts)) {
      V0 <- .amd_v43_kmeans_pp_init(X_sub, c_eff, sample_weights = w_norm, greedy = greedy_d2)
      if (c_eff < c_val) {
        V0 <- rbind(V0, V0[rep(1L, c_val - c_eff), , drop = FALSE])
      }
      max_it_s <- if (s <= 5L) max_iter else min(max_iter, 100L)
      res <- .amd_v43_run_bezdek_loop(X_sub, V0, p_star, m_star, max_it_s, tol, w_norm, log_sw, x_norm2 = x_norm2)
      V <- res$V; U <- res$U; obj <- res$obj
      unc_objs <- c(unc_objs, obj)
      if (obj < best_unc_obj) {
        best_unc_obj <- obj; best_unc_V <- V; best_unc_U <- U
      }

      if (!isTRUE(use_admissibility_guard) || n_min <= 1L) {
        is_adm <- TRUE
      } else {
        lbl <- .amd_v43_hard_labels(U)
        adm_mask <- .amd_v43_cluster_admissibility_mask(lbl, c_val, n_rows, w_norm, pi_adm = pi_adm)
        is_adm <- all(adm_mask)
        if (!is_adm && max_reseed_adm > 0L) {
          for (rs in seq_len(max_reseed_adm)) {
            if (is_adm || !any(adm_mask)) break
            good_cl <- which(adm_mask)
            bad_cl <- which(!adm_mask)
            good_pts <- which(lbl %in% good_cl)
            if (length(good_pts) <= n_min) break
            X_good <- X_sub[good_pts, , drop = FALSE]
            w_good <- if (!is.null(w_norm)) w_norm[good_pts] else rep(1.0 / n_rows, length(good_pts))
            d2_good <- .amd_v43_row_min(.amd_v43_squared_distances(X_good, V[good_cl, , drop = FALSE]))
            V_rs <- V
            for (bg in bad_cl) {
              wp <- d2_good * w_good
              wp_sum <- sum(wp)
              nnz_wp <- sum(wp > 1e-30)
              if (wp_sum <= 1e-24 || nnz_wp == 0L) {
                pick_local <- sample.int(nrow(X_good), size = 1L)
              } else {
                l_cand <- min(32L, nnz_wp)
                c_idx <- .amd_v43_sample_prob(nrow(X_good), size = l_cand, replace = FALSE, prob = wp / wp_sum)
                cd2 <- .amd_v43_squared_distances(X_good[c_idx, , drop = FALSE], X_good)
                d2_mat <- matrix(rep(d2_good, each = l_cand), nrow = l_cand, ncol = length(d2_good))
                drop_m <- pmax(d2_mat - cd2, 0.0)
                dim(drop_m) <- dim(cd2)
                gains <- as.double(drop_m %*% w_good)
                cap_mask <- cd2 < d2_mat
                dim(cap_mask) <- dim(cd2)
                cap_cnt <- rowSums(cap_mask)
                cap_mass <- as.double(cap_mask %*% w_good)
                viable_cand <- (cap_cnt >= n_min) & (cap_mass >= pi_adm)
                if (any(viable_cand)) {
                  gains_use <- ifelse(viable_cand, gains, -1.0)
                  best_c <- which.max(gains_use)
                } else {
                  best_c <- which.max(gains)
                }
                pick_local <- c_idx[[best_c]]
                d2_good <- pmin(d2_good, cd2[best_c, ])
              }
              V_rs[bg, ] <- X_good[pick_local, ]
            }
            res2 <- .amd_v43_run_bezdek_loop(X_sub, V_rs, p_star, m_star, max(45L, max_it_s %/% 2L), tol, w_norm, log_sw, x_norm2 = x_norm2)
            V <- res2$V; U <- res2$U; obj <- res2$obj
            lbl <- .amd_v43_hard_labels(U)
            adm_mask <- .amd_v43_cluster_admissibility_mask(lbl, c_val, n_rows, w_norm, pi_adm = pi_adm)
            is_adm <- all(adm_mask)
          }
        }
      }

      if (is_adm) {
        adm_objs <- c(adm_objs, obj)
        if (obj < best_adm_obj) {
          best_adm_obj <- obj; best_adm_V <- V; best_adm_U <- U
        }
      }
    }

    if (!is.null(best_adm_V)) {
      consensus_frac <- mean(adm_objs <= best_adm_obj * 1.015 + 1e-9)
      deg_prem <- max(0.0, log(max(best_adm_obj, 1e-30) / max(best_unc_obj, 1e-30)))
      list(
        centers = best_adm_V,
        U_sub = best_adm_U,
        best_obj = best_adm_obj,
        best_unc_obj = best_unc_obj,
        degeneracy_log_premium = deg_prem,
        degenerate_all_starts = 0.0,
        consensus_frac = consensus_frac
      )
    } else {
      consensus_frac <- mean(unc_objs <= best_unc_obj * 1.015 + 1e-9)
      list(
        centers = best_unc_V,
        U_sub = best_unc_U,
        best_obj = best_unc_obj,
        best_unc_obj = best_unc_obj,
        degeneracy_log_premium = 0.0,
        degenerate_all_starts = 1.0,
        consensus_frac = consensus_frac
      )
    }
  })
}

.amd_v43_fit_fcma_size_variable <- function(X_win, c_val, p_star, V_fcm, seed = 1L, max_iter = 95L, tol = 1e-5) {
  n <- nrow(X_win)
  if (c_val >= n || n < 2L * c_val) return(V_fcm)
  m <- 1.0 + 1.0 / p_star

  .amd_with_seed(seed, {
    d2_base <- .amd_v43_squared_distances(X_win, V_fcm)
    min_d2_base <- .amd_v43_row_min(d2_base)
    dc <- .amd_v43_squared_distances(V_fcm, V_fcm)
    diag(dc) <- Inf
    dup_idx <- which.min(dc)
    replace_slot <- ((dup_idx - 1L) %/% c_val) + 1L

    inits <- list(V_fcm)
    tw_sum <- sum(min_d2_base)
    for (s_i in 1:2) {
      V_cand <- V_fcm
      i_tail <- if (tw_sum > 1e-18) .amd_v43_sample_prob(n, size = 1L, replace = FALSE, prob = min_d2_base / tw_sum) else sample.int(n, size = 1L)
      slot_use <- if (s_i == 1L) replace_slot else c_val
      V_cand[slot_use, ] <- X_win[i_tail, ]
      inits[[length(inits) + 1L]] <- V_cand
    }

    best_j <- Inf
    best_V <- V_fcm

    x_norm2 <- rowSums(X_win * X_win)
    for (idx_init in seq_along(inits)) {
      V <- inits[[idx_init]]
      la <- rep(-log(as.double(c_val)), c_val)
      for (it in seq_len(max_iter)) {
        d2 <- .amd_v43_squared_distances(X_win, V, a2 = x_norm2) + 1e-12
        log_d2 <- log(d2)
        lg <- (-p_star * log_d2) + rep(la, each = n)
        lg_max <- .amd_v43_row_max(lg)
        lse_row <- lg_max + log(rowSums(exp(lg - lg_max)))
        lU <- lg - lse_row
        lW <- m * lU
        lw_max <- .amd_v43_col_max(lW)
        Wn <- exp(lW - rep(lw_max, each = n))
        W_sum <- pmax(colSums(Wn), 1e-300)
        Vn <- crossprod(Wn, X_win) / W_sum

        ls_arg <- lW + log_d2
        ls_max <- .amd_v43_col_max(ls_arg)
        lS <- ls_max + log(pmax(colSums(exp(ls_arg - rep(ls_max, each = n))), 1e-300))
        la_raw <- lS / m
        la <- la_raw - .amd_v43_logsumexp(la_raw)

        shift <- max(sqrt(rowSums((Vn - V)^2)))
        V <- Vn
        if (shift <= tol) break
      }

      d2 <- .amd_v43_squared_distances(X_win, V) + 1e-12
      log_d2 <- log(d2)
      lg <- sweep(-p_star * log_d2, 2L, la, "+")
      lg_max <- .amd_v43_row_max(lg)
      lU <- lg - (lg_max + log(rowSums(exp(lg - lg_max))))
      if (idx_init > 1L) {
        cnt_hard <- tabulate(.amd_v43_hard_labels(lU), nbins = c_val)
        if (min(cnt_hard) < 3L) next
      }
      ls_arg <- m * lU + log_d2
      ls_max <- .amd_v43_col_max(ls_arg)
      lS <- ls_max + log(pmax(colSums(exp(sweep(ls_arg, 2L, ls_max, "-"))), 1e-300))
      j_fcma <- sum(exp((1.0 - m) * la + lS)) / as.double(n)
      if (is.finite(j_fcma) && j_fcma < best_j) {
        best_j <- j_fcma
        best_V <- V
      }
    }
    best_V
  })
}

.amd_v43_streaming_refine_and_score <- function(X, mu, rms, V_init, p_star, m_star,
                                                coreset_size = 2400L, refine_iters = 6L,
                                                chunk_size = 25000L, frame = NULL) {
  n <- nrow(X)
  d <- ncol(V_init)
  c_val <- nrow(V_init)
  V <- V_init
  starts <- seq.int(1L, n, by = chunk_size)

  if (n > coreset_size && refine_iters > 0L) {
    for (it in seq_len(refine_iters)) {
      alpha <- rep(-Inf, c_val)
      num_acc <- matrix(0.0, nrow = c_val, ncol = d)
      den_acc <- numeric(c_val)

      for (st in starts) {
        en <- min(n, st + chunk_size - 1L)
        blk <- .amd_v43_standardize_matrix(X[st:en, , drop = FALSE], mu, rms)
        if (!is.null(frame)) blk <- .amd_v43_project_canonical_frame(blk, frame)
        dist2 <- .amd_v43_squared_distances(blk, V)
        mo <- .amd_v43_memberships_and_obj(dist2, p_star, m_star)
        blk_max <- .amd_v43_col_max(mo$log_um)
        new_alpha <- pmax(alpha, blk_max)
        scale_prev <- ifelse(is.finite(alpha), exp(alpha - new_alpha), 0.0)
        num_acc <- num_acc * scale_prev
        den_acc <- den_acc * scale_prev
        W_blk <- exp(sweep(mo$log_um, 2L, new_alpha, "-"))
        num_acc <- num_acc + crossprod(W_blk, blk)
        den_acc <- den_acc + colSums(W_blk)
        alpha <- new_alpha
      }

      valid <- den_acc > 1e-300
      V_new <- V
      if (any(valid)) V_new[valid, ] <- num_acc[valid, , drop = FALSE] / den_acc[valid]
      shift <- max(sqrt(rowSums((V_new - V)^2)))
      V <- V_new
      if (shift <= 1e-6) break
    }
  }

  sum_max_u <- 0.0
  sum_gap2 <- 0.0
  sum_entropy <- 0.0
  sum_soft_mass <- numeric(c_val)
  hard_counts <- integer(c_val)
  hard_sum_max_u <- numeric(c_val)
  sum_within_disp <- 0.0

  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    blk <- .amd_v43_standardize_matrix(X[st:en, , drop = FALSE], mu, rms)
    if (!is.null(frame)) blk <- .amd_v43_project_canonical_frame(blk, frame)
    nb <- nrow(blk)
    dist2 <- .amd_v43_squared_distances(blk, V)
    mo <- .amd_v43_memberships_and_obj(dist2, p_star, m_star)
    U <- mo$U

    hard_lbl <- .amd_v43_hard_labels(U)
    lin_top1 <- seq_len(nb) + (hard_lbl - 1L) * nb
    u_top1 <- U[lin_top1]
    U_masked <- U
    U_masked[lin_top1] <- -Inf
    u_top2 <- .amd_v43_row_max(U_masked)

    sum_max_u <- sum_max_u + sum(u_top1)
    sum_gap2 <- sum_gap2 + sum(u_top1 - u_top2)
    sum_entropy <- sum_entropy - sum(U * log(pmax(U, 1e-300)))
    sum_soft_mass <- sum_soft_mass + colSums(U)
    sum_within_disp <- sum_within_disp + sum(dist2[lin_top1])

    hard_counts <- hard_counts + tabulate(hard_lbl, nbins = c_val)
    for (g_i in seq_len(c_val)) {
      m_g <- (hard_lbl == g_i)
      if (any(m_g)) hard_sum_max_u[[g_i]] <- hard_sum_max_u[[g_i]] + sum(u_top1[m_g])
    }
  }

  mean_max_u <- sum_max_u / as.double(n)
  amd_canonical <- max(0.0, mean_max_u - 1.0 / as.double(c_val))
  amd_norm <- .amd_v43_clip((as.double(c_val) * mean_max_u - 1.0) / as.double(c_val - 1L), 0.0, 1.0)
  gap2 <- sum_gap2 / as.double(n)
  h_norm <- (sum_entropy / as.double(n)) / log(as.double(c_val))
  soft_fracs <- sum_soft_mass / as.double(n)
  hard_fracs <- as.double(hard_counts) / as.double(n)

  per_cluster_amd <- numeric(c_val)
  occ <- hard_counts > 0L
  if (any(occ)) {
    mean_u_g <- hard_sum_max_u[occ] / as.double(hard_counts[occ])
    per_cluster_amd[occ] <- pmax(0.0, (as.double(c_val) * mean_u_g - 1.0) / as.double(c_val - 1L))
  }
  amd_bal <- if (any(occ)) mean(per_cluster_amd[occ]) else 0.0
  amd_min <- min(per_cluster_amd)

  list(
    centers = V,
    amd_canonical = amd_canonical,
    amd = amd_norm,
    amd_bal = .amd_v43_clip(amd_bal, 0.0, 1.0),
    amd_min = .amd_v43_clip(amd_min, 0.0, 1.0),
    gap2 = gap2,
    h_norm = .amd_v43_clip(h_norm, 0.0, 1.0),
    soft_fracs = soft_fracs,
    hard_fracs = hard_fracs,
    hard_counts = hard_counts,
    within_disp = sum_within_disp / as.double(n)
  )
}

.amd_v43_build_lightweight_coreset <- function(X, mu, rms, coreset_size, chunk_size = 25000L) {
  n <- nrow(X)
  if (n <= coreset_size) {
    X_std <- .amd_v43_standardize_matrix(X, mu, rms)
    return(list(X_core = X_std, weights = rep(1.0 / n, n)))
  }
  sq_norms <- numeric(n)
  starts <- seq.int(1L, n, by = chunk_size)
  for (st in starts) {
    en <- min(n, st + chunk_size - 1L)
    blk <- .amd_v43_standardize_matrix(X[st:en, , drop = FALSE], mu, rms)
    sq_norms[st:en] <- rowSums(blk * blk)
  }
  sum_sq <- sum(sq_norms)
  q <- 0.5 / as.double(n) + 0.5 * (sq_norms / max(sum_sq, 1e-18))
  q <- q / sum(q)
  idx <- sort.int(.amd_v43_sample_prob(n, size = coreset_size, replace = FALSE, prob = q))
  X_core <- .amd_v43_standardize_matrix(X[idx, , drop = FALSE], mu, rms)
  w <- 1.0 / (as.double(coreset_size) * q[idx])
  w <- w / sum(w)
  list(X_core = X_core, weights = w)
}

#' Compute Canonical Fixed m = 2 Streaming AMD Curve on Large Matrices
#'
#' Computes the canonical `AMDconfigurations` trajectory
#' \eqn{\mathrm{AMD}(c) = \overline{u}_{\max} - 1/c} at fixed \eqn{m = 2}
#' in linear \eqn{\Theta(N D c)} per-pass streaming memory without allocating
#' \eqn{O(N^2)} pairwise distance matrices (reproducing the 668,602-cell Marine
#' Atlas curve to \eqn{\le 6.3 \times 10^{-4}} in seconds).
#'
#' @param data Numeric matrix or data frame (`N` rows, `D` columns).
#' @param c_values Integer vector of candidate resolutions (`>= 2`).
#' @param coreset_size Integer Bachem--Lucic--Krause coreset size (`2400L`).
#' @param n_starts Integer number of `D^2` initializations per `c` (`10L`).
#' @param max_iter Integer max iterations on coreset (`180L`).
#' @param refine_iters Integer max full-data streaming Bezdek passes (`6L`).
#' @param scale_data Logical; standardize columns to zero mean and unit SD
#'   before global RMS scaling (`FALSE` by default).
#' @param seed Positive integer seed (caller's RNG state is preserved).
#'
#' @return Named numeric vector of canonical \eqn{m = 2} AMD values.
#' @examples
#' set.seed(42)
#' X <- rbind(
#'   matrix(rnorm(80 * 3, mean = -3), ncol = 3),
#'   matrix(rnorm(80 * 3, mean = 3), ncol = 3)
#' )
#' compute_canonical_m2_curve_streaming(X, c_values = 2:4, n_starts = 2L, seed = 101L)
#' @export
compute_canonical_m2_curve_streaming <- function(data,
                                                 c_values = 2:9,
                                                 coreset_size = 2400L,
                                                 n_starts = 10L,
                                                 max_iter = 180L,
                                                 refine_iters = 6L,
                                                 scale_data = FALSE,
                                                 seed = 2026L) {
  .preserve_caller_rng({
  X <- as.matrix(data)
  if (!is.numeric(X)) stop("data must be numeric.", call. = FALSE)
  X <- X[stats::complete.cases(X), , drop = FALSE]
  storage.mode(X) <- "double"
  if (any(!is.finite(X))) stop("data contains non-finite values.", call. = FALSE)
  if (isTRUE(scale_data)) {
    sds <- apply(X, 2L, stats::sd)
    if (any(!is.finite(sds) | sds <= 0)) stop("cannot scale zero-variance columns.", call. = FALSE)
    X <- scale(X)
  }
  c_values <- as.integer(c_values)
  if (any(c_values < 2L)) stop("c_values must be >= 2.", call. = FALSE)

  seed_base <- .amd_v43_derive_seed(seed, 0.0)
  st <- .amd_v43_streaming_mean_and_rms(X)
  core <- .amd_with_seed(seed_base, {
    if (nrow(X) > coreset_size) {
      .amd_v43_build_lightweight_coreset(X, st$mu, st$rms, coreset_size = as.integer(coreset_size))
    } else {
      list(X_core = .amd_v43_standardize_matrix(X, st$mu, st$rms), weights = NULL)
    }
  })

  out <- numeric(length(c_values))
  names(out) <- as.character(c_values)
  for (i in seq_along(c_values)) {
    cv <- c_values[[i]]
    fit_c <- .amd_v43_fit_fcm_single_c(
      core$X_core, c_val = cv, p_star = 1.0, m_star = 2.0,
      n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
      seed = .amd_v43_derive_seed(seed_base, 97.0 * cv), sample_weights = core$weights,
      greedy_d2 = FALSE, use_admissibility_guard = FALSE
    )
    full_c <- .amd_v43_streaming_refine_and_score(
      X, mu = st$mu, rms = st$rms, V_init = fit_c$centers,
      p_star = 1.0, m_star = 2.0,
      coreset_size = as.integer(coreset_size), refine_iters = as.integer(refine_iters)
    )
    out[[i]] <- full_c$amd_canonical
  }
  out
  })
}

.amd_v43_adjusted_rand_score <- function(u, v) {
  n <- length(u)
  if (n <= 1L) return(1.0)
  fu <- match(u, unique(u))
  fv <- match(v, unique(v))
  ku <- max(fu)
  kv <- max(fv)
  tab <- matrix(tabulate(fu + (fv - 1L) * ku, nbins = ku * kv), nrow = ku, ncol = kv)
  c2 <- function(x) sum(as.double(x) * (as.double(x) - 1.0)) * 0.5
  sum_comb <- c2(tab)
  a_comb <- c2(rowSums(tab))
  b_comb <- c2(colSums(tab))
  tot_comb <- as.double(n) * (as.double(n) - 1.0) * 0.5
  prod_ab <- (a_comb * b_comb) / tot_comb
  mean_ab <- 0.5 * (a_comb + b_comb)
  denom <- mean_ab - prod_ab
  if (abs(denom) <= 1e-15) {
    return(if (abs(sum_comb - prod_ab) <= 1e-15) 1.0 else 0.0)
  }
  (sum_comb - prod_ab) / denom
}

.amd_v43_normalized_mutual_info <- function(u, v) {
  n <- length(u)
  if (n <= 1L) return(1.0)
  fu <- match(u, unique(u))
  fv <- match(v, unique(v))
  ku <- max(fu); kv <- max(fv)
  tab <- matrix(tabulate(fu + (fv - 1L) * ku, nbins = ku * kv), nrow = ku, ncol = kv)
  p_ij <- tab / as.double(n)
  p_i <- rowSums(p_ij)
  p_j <- colSums(p_ij)
  h_u <- -sum(p_i[p_i > 0] * log(p_i[p_i > 0]))
  h_v <- -sum(p_j[p_j > 0] * log(p_j[p_j > 0]))
  if (h_u <= 1e-15 && h_v <= 1e-15) return(1.0)
  if (h_u <= 1e-15 || h_v <= 1e-15) return(0.0)
  nz <- which(p_ij > 0, arr.ind = TRUE)
  p_nz <- p_ij[nz]
  denom_nz <- p_i[nz[, 1L]] * p_j[nz[, 2L]]
  mi <- max(0.0, sum(p_nz * log(p_nz / denom_nz)))
  2.0 * mi / (h_u + h_v)
}

.amd_v43_hungarian_max <- function(S) {
  # Exact O(m^3) Hungarian algorithm maximizing sum S[i, assign[i]] on square m x m matrix (m <= 16)
  m <- nrow(S)
  if (m == 1L) return(1L)
  C <- max(S) - S
  u <- numeric(m + 1L)
  v <- numeric(m + 1L)
  p <- integer(m + 1L)
  way <- integer(m + 1L)

  for (i in seq_len(m)) {
    p[[1L]] <- i
    j0 <- 1L
    minv <- rep(Inf, m + 1L)
    used <- rep(FALSE, m + 1L)
    repeat {
      used[[j0]] <- TRUE
      i0 <- p[[j0]]
      delta <- Inf
      j1 <- 1L
      for (j in 2:(m + 1L)) {
        if (!used[[j]]) {
          cur <- C[i0, j - 1L] - u[[i0]] - v[[j]]
          if (cur < minv[[j]]) {
            minv[[j]] <- cur
            way[[j]] <- j0
          }
          if (minv[[j]] < delta) {
            delta <- minv[[j]]
            j1 <- j
          }
        }
      }
      for (j in seq_len(m + 1L)) {
        if (used[[j]]) {
          u[[p[[j]]]] <- u[[p[[j]]]] + delta
          v[[j]] <- v[[j]] - delta
        } else {
          minv[[j]] <- minv[[j]] - delta
        }
      }
      j0 <- j1
      if (p[[j0]] == 0L) break
    }
    repeat {
      j1 <- way[[j0]]
      p[[j0]] <- p[[j1]]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  ans <- integer(m)
  for (j in 2:(m + 1L)) {
    if (p[[j]] > 0L) ans[[p[[j]]]] <- j - 1L
  }
  ans
}

.amd_v43_kde_valley_v2 <- function(t_vals, t_a, t_b, n_grid = 129L, silver = 1.15) {
  nt <- length(t_vals)
  if (nt < 6L || abs(t_b - t_a) < 1e-12) return(1.0)
  if (t_a > t_b) { tmp <- t_a; t_a <- t_b; t_b <- tmp }
  near_a <- abs(t_vals - t_a) <= abs(t_vals - t_b)
  resid <- ifelse(near_a, t_vals - t_a, t_vals - t_b)
  s_mad <- 1.4826 * stats::median(abs(resid - stats::median(resid)))
  s_std <- .amd_v43_np_std0(resid)
  s_w <- if (s_mad <= 1e-12) s_std else min(s_mad, if (s_std > 1e-12) s_std else s_mad)
  if (s_w <= 1e-12) return(1.0)

  u_vals <- sort(unique(t_vals))
  gap <- if (length(u_vals) > 1L) min(diff(u_vals)) else 0.0
  tie_frac <- 1.0 - as.double(length(u_vals)) / as.double(nt)
  bw <- max(silver * s_w * (as.double(nt)^(-0.20)), 0.05 * s_w, if (tie_frac > 0.05) gap else 0.0, 1e-12)

  grid <- seq(t_a - s_w, t_b + s_w, length.out = n_grid)
  diff_m <- outer(grid, t_vals, "-") / bw
  dens <- rowMeans(exp(-0.5 * (diff_m * diff_m)))

  ia <- min(max(findInterval(t_a, grid, left.open = TRUE) + 1L, 1L), n_grid)
  ib <- min(max(findInterval(t_b, grid, left.open = TRUE) + 1L, 1L), n_grid)
  if (ib <= ia + 1L) return(1.0)
  iv <- ia - 1L + which.min(dens[ia:ib])
  if (iv == ia || iv == ib) return(1.0)
  peak_low <- min(max(dens[1:iv]), max(dens[iv:n_grid]))
  if (peak_low <= 1e-300) return(1.0)
  .amd_v43_clip(dens[[iv]] / peak_low, 0.0, 1.0)
}

.amd_v43_maximin_grid_path_density <- function(dens_grid, sr, sc, dr, dc) {
  if (sr == dr && sc == dc) return(dens_grid[sr, sc])
  nr_tot <- nrow(dens_grid)
  nc_tot <- ncol(dens_grid)
  n_cells <- nr_tot * nc_tot

  best <- rep(-1.0, n_cells)
  start_id <- sr + (sc - 1L) * nr_tot
  dst_id <- dr + (dc - 1L) * nr_tot
  s_val <- dens_grid[[start_id]]
  best[[start_id]] <- s_val

  # Binary max-heap of capacity n_cells * 4
  cap <- n_cells * 4L
  h_val <- numeric(cap)
  h_id <- integer(cap)
  h_sz <- 1L
  h_val[[1L]] <- s_val
  h_id[[1L]] <- start_id

  while (h_sz > 0L) {
    cur_d <- h_val[[1L]]
    cur_id <- h_id[[1L]]
    # Pop root
    last_v <- h_val[[h_sz]]
    last_i <- h_id[[h_sz]]
    h_sz <- h_sz - 1L
    if (h_sz > 0L) {
      pos <- 1L
      repeat {
        l <- pos * 2L
        if (l > h_sz) break
        r_ch <- l + 1L
        mx_c <- if (r_ch <= h_sz && h_val[[r_ch]] > h_val[[l]]) r_ch else l
        if (last_v >= h_val[[mx_c]]) break
        h_val[[pos]] <- h_val[[mx_c]]
        h_id[[pos]] <- h_id[[mx_c]]
        pos <- mx_c
      }
      h_val[[pos]] <- last_v
      h_id[[pos]] <- last_i
    }

    if (cur_id == dst_id) return(cur_d)
    if (cur_d < best[[cur_id]] - 1e-18) next

    cc <- ((cur_id - 1L) %/% nr_tot) + 1L
    rr <- cur_id - (cc - 1L) * nr_tot

    nbrs <- integer(0L)
    if (rr > 1L)      nbrs <- c(nbrs, cur_id - 1L)
    if (rr < nr_tot)  nbrs <- c(nbrs, cur_id + 1L)
    if (cc > 1L)      nbrs <- c(nbrs, cur_id - nr_tot)
    if (cc < nc_tot)  nbrs <- c(nbrs, cur_id + nr_tot)

    for (nid in nbrs) {
      nd <- min(cur_d, dens_grid[[nid]])
      if (nd > best[[nid]] + 1e-18) {
        best[[nid]] <- nd
        h_sz <- h_sz + 1L
        pos <- h_sz
        while (pos > 1L) {
          par <- pos %/% 2L
          if (h_val[[par]] >= nd) break
          h_val[[pos]] <- h_val[[par]]
          h_id[[pos]] <- h_id[[par]]
          pos <- par
        }
        h_val[[pos]] <- nd
        h_id[[pos]] <- nid
      }
    }
  }
  0.0
}

.amd_v43_weiszfeld_huber <- function(X_g, tau_huber, n_weisz = 8L) {
  n_g <- nrow(X_g)
  m <- colMeans(X_g)
  if (n_g <= 2L) return(list(center = m, weights = rep(1.0, n_g)))
  df0 <- sweep(X_g, 2L, m, "-")
  scale_floor <- 1e-9 * max(sqrt(mean(rowSums(df0 * df0))), 1e-12)
  for (it in seq_len(n_weisz)) {
    df <- sweep(X_g, 2L, m, "-")
    dists <- sqrt(rowSums(df * df))
    inv_d <- 1.0 / pmax(dists, scale_floor)
    m_new <- as.double(crossprod(inv_d, X_g)) / max(sum(inv_d), 1e-300)
    if (sqrt(sum((m_new - m)^2)) <= scale_floor) {
      m <- m_new
      break
    }
    m <- m_new
  }
  df <- sweep(X_g, 2L, m, "-")
  r <- sqrt(rowSums(df * df))
  s_g <- max(stats::median(r), scale_floor)
  omega <- pmin(1.0, (tau_huber * s_g) / pmax(r, scale_floor))
  c_g <- as.double(crossprod(omega, X_g)) / max(sum(omega), 1e-300)
  list(center = c_g, weights = omega)
}

.amd_v43_bridge_2d_oos_fold_depth <- function(X_tr_a, X_tr_b, X_te_a, X_te_b, w_dir,
                                              ca_1d, cb_1d, wa, wb, n_grid = 38L) {
  d <- ncol(X_tr_a)
  if (d < 2L || nrow(X_te_a) < 3L || nrow(X_te_b) < 3L) {
    t_a <- as.double(X_te_a %*% w_dir)
    t_b <- as.double(X_te_b %*% w_dir)
    return(1.0 - .amd_v43_kde_valley_v2(c(t_a, t_b), stats::median(t_a), stats::median(t_b)))
  }
  ra_mat <- sweep(X_tr_a, 2L, ca_1d, "-") * wa
  rb_mat <- sweep(X_tr_b, 2L, cb_1d, "-") * wb
  R_tr <- rbind(ra_mat, rb_mat)
  proj <- as.double(R_tr %*% w_dir)
  R_perp <- R_tr - outer(proj, w_dir)
  sv <- svd(R_perp, nu = 0L, nv = 1L)
  if (length(sv$d) == 0L || sv$d[[1L]] <= 1e-12) {
    t_a <- as.double(X_te_a %*% w_dir)
    t_b <- as.double(X_te_b %*% w_dir)
    return(1.0 - .amd_v43_kde_valley_v2(c(t_a, t_b), stats::median(t_a), stats::median(t_b)))
  }
  u_dir <- sv$v[, 1L]
  u_dir <- u_dir - sum(u_dir * w_dir) * w_dir
  un <- sqrt(sum(u_dir * u_dir))
  if (un <= 1e-12) {
    t_a <- as.double(X_te_a %*% w_dir)
    t_b <- as.double(X_te_b %*% w_dir)
    return(1.0 - .amd_v43_kde_valley_v2(c(t_a, t_b), stats::median(t_a), stats::median(t_b)))
  }
  u_dir <- u_dir / un
  mx_u <- which.max(abs(u_dir))
  if (u_dir[[mx_u]] < 0.0) u_dir <- -u_dir

  basis <- cbind(w_dir, u_dir)
  Ta <- X_te_a %*% basis
  Tb <- X_te_b %*% basis
  T_all <- rbind(Ta, Tb)
  m_te <- nrow(T_all)

  ma <- apply(Ta, 2L, stats::median)
  mb <- apply(Tb, 2L, stats::median)
  da2 <- rowSums(sweep(T_all, 2L, ma, "-")^2)
  db2 <- rowSums(sweep(T_all, 2L, mb, "-")^2)
  near_a <- da2 <= db2
  resid <- sweep(T_all, 2L, mb, "-")
  if (any(near_a)) resid[near_a, ] <- sweep(T_all[near_a, , drop = FALSE], 2L, ma, "-")

  sw <- numeric(2L); bw <- numeric(2L)
  for (j in 1:2) {
    rj <- resid[, j]
    mad_j <- 1.4826 * stats::median(abs(rj - stats::median(rj)))
    std_j <- .amd_v43_np_std0(rj)
    sj <- if (mad_j <= 1e-12) std_j else min(mad_j, if (std_j > 1e-12) std_j else mad_j)
    sj <- max(sj, 1e-8)
    sw[[j]] <- sj
    uj <- sort(unique(T_all[, j]))
    gap_j <- if (length(uj) > 1L) min(diff(uj)) else 0.0
    ties_j <- 1.0 - as.double(length(uj)) / as.double(m_te)
    bw[[j]] <- max(1.10 * sj * (as.double(m_te)^(-1.0 / 6.0)), 0.06 * sj, if (ties_j > 0.05) gap_j else 0.0, 1e-9)
  }

  g0 <- seq(min(ma[[1L]], mb[[1L]]) - 1.5 * sw[[1L]], max(ma[[1L]], mb[[1L]]) + 1.5 * sw[[1L]], length.out = n_grid)
  g1 <- seq(min(ma[[2L]], mb[[2L]]) - 1.5 * sw[[2L]], max(ma[[2L]], mb[[2L]]) + 1.5 * sw[[2L]], length.out = n_grid)

  E0 <- exp(-0.5 * ((outer(g0, T_all[, 1L], "-") / bw[[1L]])^2))
  E1 <- exp(-0.5 * ((outer(g1, T_all[, 2L], "-") / bw[[2L]])^2))
  dens_2d <- tcrossprod(E0, E1) / as.double(m_te)

  local_peak <- function(m_pt) {
    r0 <- which.min(abs(g0 - m_pt[[1L]]))
    c0 <- which.min(abs(g1 - m_pt[[2L]]))
    r_lo <- max(1L, r0 - 2L); r_hi <- min(n_grid, r0 + 2L)
    c_lo <- max(1L, c0 - 2L); c_hi <- min(n_grid, c0 + 2L)
    patch <- dens_2d[r_lo:r_hi, c_lo:c_hi, drop = FALSE]
    # Match NumPy C-order argmax (row-major tie breaking) via t(patch)
    tp <- t(patch)
    idx_f <- which.max(tp)
    dr_p <- ((idx_f - 1L) %/% ncol(patch)) + 1L
    dc_p <- idx_f - (dr_p - 1L) * ncol(patch)
    rr <- r_lo + dr_p - 1L
    cc <- c_lo + dc_p - 1L
    c(rr = rr, cc = cc, val = dens_2d[rr, cc])
  }

  pa <- local_peak(ma)
  pb <- local_peak(mb)
  peak_low <- min(pa[["val"]], pb[["val"]])
  if (peak_low <= 1e-300 || (pa[["rr"]] == pb[["rr"]] && pa[["cc"]] == pb[["cc"]])) return(0.0)
  f_saddle <- .amd_v43_maximin_grid_path_density(
    dens_2d, as.integer(pa[["rr"]]), as.integer(pa[["cc"]]), as.integer(pb[["rr"]]), as.integer(pb[["cc"]])
  )
  1.0 - .amd_v43_clip(f_saddle / peak_low, 0.0, 1.0)
}

.amd_v43_pairwise_oos_fisher_and_bridge2d <- function(Xv, V, lbl, c_val, d_eff = 4.0,
                                                      huber_q = 0.99, compute_2d_bridge = TRUE) {
  n_v <- nrow(Xv)
  d <- ncol(Xv)
  counts <- tabulate(lbl, nbins = c_val)
  occ_clusters <- which(counts >= 3L)
  if (length(occ_clusters) < 2L) return(c(0.0, 0.0, 0.0, 0.0))

  nu_h <- max(1.0, as.double(d_eff))
  tau_huber <- sqrt(stats::qchisq(huber_q, df = nu_h) / max(stats::qchisq(0.5, df = nu_h), 1e-12))

  centered <- Xv - V[lbl, , drop = FALSE]
  radii_all <- sqrt(rowSums(centered * centered))
  omega_all <- rep(1.0, n_v)
  for (g in occ_clusters) {
    idx_g <- which(lbl == g)
    rg <- radii_all[idx_g]
    sg <- max(stats::median(rg), 1e-12)
    omega_all[idx_g] <- pmin(1.0, (tau_huber * sg) / pmax(rg, 1e-12))
  }
  w2_sum <- max(sum(omega_all * omega_all), 1e-18)
  w_cent <- centered * omega_all
  Sigma_W <- crossprod(w_cent) / w2_sum
  gamma_w <- 0.15 * (sum(diag(Sigma_W)) / as.double(d)) + 1e-6
  eig_w <- eigen(Sigma_W + diag(gamma_w, d), symmetric = TRUE)
  W_loc <- eig_w$vectors %*% (t(eig_w$vectors) / sqrt(pmax(eig_w$values, 1e-8)))
  Vw_c <- V %*% W_loc

  pair_dc2 <- numeric(0L); pair_ga <- integer(0L); pair_gb <- integer(0L)
  for (ii in seq_len(length(occ_clusters) - 1L)) {
    for (jj in (ii + 1L):length(occ_clusters)) {
      ga <- occ_clusters[[ii]]; gb <- occ_clusters[[jj]]
      pair_dc2 <- c(pair_dc2, sum((Vw_c[ga, ] - Vw_c[gb, ])^2))
      pair_ga <- c(pair_ga, ga)
      pair_gb <- c(pair_gb, gb)
    }
  }
  ord_p <- order(pair_dc2)
  n_eval <- min(length(ord_p), max(3L, 2L * c_val))
  ord_p <- ord_p[seq_len(n_eval)]

  f_depths <- numeric(n_eval)
  b_depths <- numeric(n_eval)

  for (k_p in seq_len(n_eval)) {
    ga <- pair_ga[[ord_p[[k_p]]]]
    gb <- pair_gb[[ord_p[[k_p]]]]
    idx_a <- which(lbl == ga)
    idx_b <- which(lbl == gb)
    na <- length(idx_a); nb <- length(idx_b)
    if (na < 6L || nb < 6L) {
      X_ab <- Xv[c(idx_a, idx_b), , drop = FALSE]
      c_diff <- V[gb, ] - V[ga, ]
      cn <- sqrt(sum(c_diff * c_diff))
      if (cn <= 1e-12 || nrow(X_ab) < 6L) {
        f_depths[[k_p]] <- 0.0; b_depths[[k_p]] <- 0.0
      } else {
        u_dir <- c_diff / cn
        t_all <- as.double(X_ab %*% u_dir)
        ta <- stats::median(as.double(Xv[idx_a, , drop = FALSE] %*% u_dir))
        tb <- stats::median(as.double(Xv[idx_b, , drop = FALSE] %*% u_dir))
        dep <- 1.0 - .amd_v43_kde_valley_v2(t_all, ta, tb)
        f_depths[[k_p]] <- dep; b_depths[[k_p]] <- dep
      }
      next
    }

    ia1 <- idx_a[seq.int(1L, na, by = 2L)]
    ia2 <- idx_a[seq.int(2L, na, by = 2L)]
    ib1 <- idx_b[seq.int(1L, nb, by = 2L)]
    ib2 <- idx_b[seq.int(2L, nb, by = 2L)]

    folds <- list(list(ia1, ib1, ia2, ib2), list(ia2, ib2, ia1, ib1))
    fold_f <- numeric(2L); fold_b <- numeric(2L)
    for (fi in 1:2) {
      tr_a <- folds[[fi]][[1L]]; tr_b <- folds[[fi]][[2L]]
      te_a <- folds[[fi]][[3L]]; te_b <- folds[[fi]][[4L]]
      X_tr_a <- Xv[tr_a, , drop = FALSE]; X_tr_b <- Xv[tr_b, , drop = FALSE]
      wha <- .amd_v43_weiszfeld_huber(X_tr_a, tau_huber)
      whb <- .amd_v43_weiszfeld_huber(X_tr_b, tau_huber)
      cent_a <- sweep(X_tr_a, 2L, wha$center, "-") * wha$weights
      cent_b <- sweep(X_tr_b, 2L, whb$center, "-") * whb$weights
      cent_tr <- rbind(cent_a, cent_b)
      denom_w2 <- max(sum(wha$weights^2) + sum(whb$weights^2), 1e-18)
      S_tr <- crossprod(cent_tr) / denom_w2
      gam_tr <- 0.22 * (sum(diag(S_tr)) / as.double(d)) + 1e-6
      w_dir <- solve(S_tr + diag(gam_tr, d), whb$center - wha$center)
      wn <- sqrt(sum(w_dir * w_dir))
      if (wn <= 1e-12) {
        fold_f[[fi]] <- 0.0; fold_b[[fi]] <- 0.0
        next
      }
      w_dir <- w_dir / wn
      t_te_a <- as.double(Xv[te_a, , drop = FALSE] %*% w_dir)
      t_te_b <- as.double(Xv[te_b, , drop = FALSE] %*% w_dir)
      dep_1d <- 1.0 - .amd_v43_kde_valley_v2(c(t_te_a, t_te_b), stats::median(t_te_a), stats::median(t_te_b))
      fold_f[[fi]] <- dep_1d
      fold_b[[fi]] <- if (isTRUE(compute_2d_bridge)) {
        .amd_v43_bridge_2d_oos_fold_depth(
          X_tr_a, X_tr_b, Xv[te_a, , drop = FALSE], Xv[te_b, , drop = FALSE],
          w_dir, wha$center, whb$center, wha$weights, whb$weights
        )
      } else {
        dep_1d
      }
    }
    f_depths[[k_p]] <- mean(fold_f)
    b_depths[[k_p]] <- mean(fold_b)
  }

  c(min(f_depths), stats::median(f_depths), min(b_depths), stats::median(b_depths))
}

.amd_v43_compute_curve_core <- function(X, cfg = NULL, seed = 2026L) {
  cfg <- .amd_v43_resolve_cfg(cfg)
  seed_base <- .amd_v43_derive_seed(seed, 0.0)
  n <- nrow(X)
  d <- ncol(X)
  st <- .amd_v43_streaming_mean_and_rms(X)

  sampled <- .amd_with_seed(seed_base, {
    X_win_raw <- if (n <= cfg$win_size) {
      .amd_v43_standardize_matrix(X, st$mu, st$rms)
    } else {
      idx_w <- sort.int(sample.int(n, size = cfg$win_size, replace = FALSE))
      .amd_v43_standardize_matrix(X[idx_w, , drop = FALSE], st$mu, st$rms)
    }
    core_raw <- if (n > cfg$coreset_size) {
      .amd_v43_build_lightweight_coreset(X, st$mu, st$rms, coreset_size = cfg$coreset_size)
    } else {
      list(X_core = .amd_v43_standardize_matrix(X, st$mu, st$rms), weights = NULL)
    }
    list(X_win_raw = X_win_raw, X_core_raw = core_raw$X_core, w_fit = core_raw$weights)
  })

  # Intrinsic reorthogonalized row-order Gram-Schmidt canonical basis:
  # exact orthogonal isometry eliminating arbitrary O(D) rotation dependence.
  canon_frame <- .amd_v43_build_similarity_canonical_frame(
    sampled$X_win_raw, X_full = X, mu = st$mu, rms = st$rms
  )
  X_win <- .amd_v43_project_canonical_frame(sampled$X_win_raw, canon_frame)
  X_core <- .amd_v43_project_canonical_frame(sampled$X_core_raw, canon_frame)
  n_win <- nrow(X_win)
  spec <- .amd_v43_compute_bulk_and_mstar(X_win, cfg = cfg)
  p_star <- spec$p_star
  m_star <- spec$m_star

  c_values <- seq.int(as.integer(cfg$c_min), as.integer(cfg$c_max))
  per_c <- vector("list", max(c_values))

  for (cv in c_values) {
    fit_c <- .amd_v43_fit_fcm_single_c(
      X_core, c_val = cv, p_star = p_star, m_star = m_star,
      n_starts = cfg$n_starts_main, max_iter = cfg$max_iter_main,
      seed = .amd_v43_derive_seed(seed_base, 97.0 * cv), sample_weights = sampled$w_fit,
      greedy_d2 = cfg$greedy_d2, use_admissibility_guard = TRUE,
      pi_adm = cfg$pi_adm, max_reseed_adm = cfg$max_reseed_adm
    )
    full_c <- .amd_v43_streaming_refine_and_score(
      X, mu = st$mu, rms = st$rms, V_init = fit_c$centers,
      p_star = p_star, m_star = m_star,
      coreset_size = cfg$coreset_size, refine_iters = cfg$refine_iters,
      frame = canon_frame
    )
    dist2_win <- .amd_v43_squared_distances(X_win, full_c$centers)
    U_win <- .amd_v43_memberships_and_obj(dist2_win, p_star, m_star)$U
    full_c$consensus_frac <- fit_c$consensus_frac
    full_c$best_obj <- fit_c$best_obj
    full_c$degeneracy_log_premium <- fit_c$degeneracy_log_premium
    full_c$degenerate_all_starts <- fit_c$degenerate_all_starts
    full_c$U_win <- U_win
    full_c$lbl_win <- .amd_v43_hard_labels(U_win)
    per_c[[cv]] <- full_c
  }

  # Haar-Stiefel conditional Gaussian reference nulls
  n_ref <- min(n_win, as.integer(cfg$ref_size))
  X_ref_raw <- if (n_win > n_ref) {
    ref_idx <- .amd_with_seed(.amd_v43_derive_seed(seed_base, 4242.0), sort.int(sample.int(n_win, size = n_ref, replace = FALSE)))
    X_win[ref_idx, , drop = FALSE]
  } else {
    X_win
  }

  winsor_and_unit_rms <- function(M_in) {
    Mw <- .amd_v43_robust_radial_winsorize(M_in, eps = cfg$winsor_eps, k = cfg$winsor_k, iota_max = cfg$winsor_iota)
    Mw <- sweep(Mw, 2L, colMeans(Mw), "-")
    m_rms <- sqrt(max(mean(rowSums(Mw * Mw)), 1e-18))
    Mw / m_rms
  }

  X_ref <- winsor_and_unit_rms(X_ref_raw)
  s_vals <- svd(X_ref, nu = 0L, nv = 0L)$d
  r_sv <- sum(s_vals > 1e-10 * max(s_vals[[1L]], 1e-30))
  s_pos <- s_vals[seq_len(max(r_sv, 1L))]
  n_sp <- spec$n_spikes
  spike_cap_sv <- if (n_sp > 0L && length(s_pos) > n_sp) {
    g_ref <- spec$d_bulk_raw_deflated / as.double(n_ref)
    mu_mp_ref <- .amd_v43_mp_median_fast(g_ref)
    bulk_sv2 <- stats::median(s_pos[(n_sp + 1L):length(s_pos)]^2) / max(mu_mp_ref, 1e-12)
    sqrt(cfg$spike_cap_mult * bulk_sv2 * ((1.0 + sqrt(g_ref))^2))
  } else {
    NULL
  }

  eval_ref_matrix <- function(Z_mat, seed_offset) {
    nc <- length(c_values)
    a_arr <- numeric(nc); b_arr <- numeric(nc); w_arr <- numeric(nc)
    nr_z <- nrow(Z_mat)
    for (ic in seq_len(nc)) {
      cv <- c_values[[ic]]
      if (cv >= nr_z) next
      fit_z <- .amd_v43_fit_fcm_single_c(
        Z_mat, c_val = cv, p_star = p_star, m_star = m_star,
        n_starts = cfg$n_starts_null, max_iter = cfg$max_iter_null,
        seed = .amd_v43_derive_seed(seed_base, as.double(seed_offset) + 37.0 * cv),
        greedy_d2 = cfg$greedy_d2, use_admissibility_guard = TRUE,
        pi_adm = cfg$pi_adm, max_reseed_adm = cfg$max_reseed_adm
      )
      Uz <- fit_z$U_sub
      lbl_z <- .amd_v43_hard_labels(Uz)
      u1 <- Uz[seq_len(nr_z) + (lbl_z - 1L) * nr_z]
      a_arr[[ic]] <- .amd_v43_clip((as.double(cv) * mean(u1) - 1.0) / as.double(cv - 1L), 0.0, 1.0)
      cnt_z <- tabulate(lbl_z, nbins = cv)
      occ_z <- cnt_z > 0L
      if (any(occ_z)) {
        rs_z <- vapply(seq_len(cv), function(g_i) sum(u1[lbl_z == g_i]), numeric(1L))
        pc_z <- pmax(0.0, (as.double(cv) * (rs_z[occ_z] / cnt_z[occ_z]) - 1.0) / as.double(cv - 1L))
        b_arr[[ic]] <- .amd_v43_clip(mean(pc_z), 0.0, 1.0)
      }
      d2z <- .amd_v43_squared_distances(Z_mat, fit_z$centers)
      w_arr[[ic]] <- mean(d2z[seq_len(nr_z) + (lbl_z - 1L) * nr_z])
    }
    list(a = a_arr, b = b_arr, w = w_arr)
  }

  obs_ref <- eval_ref_matrix(X_ref, seed_offset = 40000L)
  B <- as.integer(cfg$n_null_draws)
  B_bulk <- max(4L, (B + 1L) %/% 2L)
  nc <- length(c_values)
  null_amd <- matrix(0.0, nrow = B, ncol = nc)
  null_bal <- matrix(0.0, nrow = B, ncol = nc)
  null_w <- matrix(0.0, nrow = B, ncol = nc)
  bulk_null_amd <- matrix(0.0, nrow = B_bulk, ncol = nc)

  for (b_i in seq_len(B)) {
    Z_full <- .amd_with_seed(.amd_v43_derive_seed(seed_base, 10007.0 + 313.0 * (b_i - 1L)), {
      winsor_and_unit_rms(.amd_v43_conditional_gaussian_null_draw(s_pos, n_ref))
    })
    ev_n <- eval_ref_matrix(Z_full, seed_offset = 50000.0 + 1000.0 * (b_i - 1L))
    null_amd[b_i, ] <- ev_n$a
    null_bal[b_i, ] <- ev_n$b
    null_w[b_i, ] <- ev_n$w

    if (b_i <= B_bulk) {
      Z_bulk <- .amd_with_seed(.amd_v43_derive_seed(seed_base, 20011.0 + 419.0 * (b_i - 1L)), {
        winsor_and_unit_rms(.amd_v43_conditional_gaussian_null_draw(s_pos, n_ref, spike_cap_sv = spike_cap_sv, n_spikes = n_sp))
      })
      ev_b <- eval_ref_matrix(Z_bulk, seed_offset = 80000.0 + 1000.0 * (b_i - 1L))
      bulk_null_amd[b_i, ] <- ev_b$a
    }
  }

  col_vars <- apply(null_amd, 2L, stats::var)
  pooled_null_sd <- sqrt(mean(col_vars)) + 0.008

  for (ic in seq_len(nc)) {
    cv <- c_values[[ic]]
    mu_a <- mean(null_amd[, ic])
    mu_b <- mean(null_bal[, ic])
    mu_w <- mean(null_w[, ic])
    mu_bulk <- mean(bulk_null_amd[, ic])
    n_ge <- sum(null_amd[, ic] >= obs_ref$a[[ic]] - 1e-12)
    p_mc <- as.double(1L + n_ge) / as.double(B + 1L)

    per_c[[cv]]$null_amd_mean <- mu_a
    per_c[[cv]]$bulk_null_amd_mean <- mu_bulk
    per_c[[cv]]$amd_excess <- obs_ref$a[[ic]] - mu_a
    per_c[[cv]]$amd_bulk_excess <- obs_ref$a[[ic]] - mu_bulk
    per_c[[cv]]$amd_mc_evidence <- 1.0 - p_mc
    per_c[[cv]]$amd_z_pooled <- (obs_ref$a[[ic]] - mu_a) / pooled_null_sd
    per_c[[cv]]$amd_bal_excess <- obs_ref$b[[ic]] - mu_b
    per_c[[cv]]$gap_disp <- log(mu_w + 1e-4) - log(obs_ref$w[[ic]] + 1e-4)
  }

  list(
    n = n,
    d = d,
    cfg = cfg,
    c_min = as.integer(cfg$c_min),
    c_max = as.integer(cfg$c_max),
    c_values = c_values,
    mu = st$mu,
    rms = st$rms,
    X_win = X_win,
    spectrum = spec,
    per_c = per_c
  )
}

.amd_v43_cross_stability <- function(X_win, c_values, p_star, m_star, cfg, seed = 2026L) {
  m_sub <- nrow(X_win)
  seed_base <- .amd_v43_derive_seed(seed, 0.0)
  perm <- .amd_with_seed(.amd_v43_derive_seed(seed_base, 777.0), sample.int(m_sub))
  splits <- if (m_sub < 160L) {
    q <- max(10L, m_sub %/% 4L)
    list(
      list(X_win[perm[(q + 1L):m_sub], , drop = FALSE], X_win[perm[1:q], , drop = FALSE]),
      list(X_win[c(perm[1:q], perm[(2L * q + 1L):m_sub]), , drop = FALSE], X_win[perm[(q + 1L):(2L * q)], , drop = FALSE])
    )
  } else {
    half <- m_sub %/% 2L
    list(list(X_win[perm[1:half], , drop = FALSE], X_win[perm[(half + 1L):(2L * half)], , drop = FALSE]))
  }

  out <- vector("list", max(c_values))
  for (cv in c_values) {
    if (cv > max(2L, m_sub %/% 4L)) {
      out[[cv]] <- list(ari_cross = 0.0, nmi_cross = 0.0, soft_sim = 0.0, min_jaccard = 0.0)
      next
    }
    aris <- numeric(0L); nmis <- numeric(0L); soft_sims <- numeric(0L); min_jaccards <- numeric(0L)
    for (idx_sp in seq_along(splits)) {
      X_a <- splits[[idx_sp]][[1L]]
      X_b <- splits[[idx_sp]][[2L]]
      if (nrow(X_a) <= cv || nrow(X_b) <= cv) next
      fit_a <- .amd_v43_fit_fcm_single_c(
        X_a, c_val = cv, p_star = p_star, m_star = m_star, n_starts = 5L, max_iter = 100L,
        seed = .amd_v43_derive_seed(seed_base, 3100.0 + 20.0 * (idx_sp - 1L) + cv),
        greedy_d2 = cfg$greedy_d2, use_admissibility_guard = TRUE, pi_adm = cfg$pi_adm, max_reseed_adm = cfg$max_reseed_adm
      )
      fit_b <- .amd_v43_fit_fcm_single_c(
        X_b, c_val = cv, p_star = p_star, m_star = m_star, n_starts = 5L, max_iter = 100L,
        seed = .amd_v43_derive_seed(seed_base, 4100.0 + 20.0 * (idx_sp - 1L) + cv),
        greedy_d2 = cfg$greedy_d2, use_admissibility_guard = TRUE, pi_adm = cfg$pi_adm, max_reseed_adm = cfg$max_reseed_adm
      )
      pairs <- list(list(X_b, fit_b$U_sub, fit_a$centers))
      if (m_sub >= 160L) pairs[[2L]] <- list(X_a, fit_a$U_sub, fit_b$centers)

      for (pr_item in pairs) {
        X_eval <- pr_item[[1L]]; U_native <- pr_item[[2L]]; V_other <- pr_item[[3L]]
        U_trans <- .amd_v43_memberships_and_obj(.amd_v43_squared_distances(X_eval, V_other), p_star, m_star)$U
        lbl_nat <- .amd_v43_hard_labels(U_native)
        lbl_trn <- .amd_v43_hard_labels(U_trans)
        aris <- c(aris, .amd_v43_adjusted_rand_score(lbl_nat, lbl_trn))
        nmis <- c(nmis, .amd_v43_normalized_mutual_info(lbl_nat, lbl_trn))

        sim_mat <- crossprod(sqrt(pmax(U_native, 0.0)), sqrt(pmax(U_trans, 0.0)))
        c_ind <- .amd_v43_hungarian_max(sim_mat)
        soft_sims <- c(soft_sims, sum(sim_mat[cbind(seq_len(cv), c_ind)]) / as.double(nrow(X_eval)))

        jacc_g <- numeric(cv)
        for (g_nat in seq_len(cv)) {
          g_trn <- c_ind[[g_nat]]
          ma <- (lbl_nat == g_nat)
          mb <- (lbl_trn == g_trn)
          un_cnt <- sum(ma | mb)
          jacc_g[[g_nat]] <- if (un_cnt > 0L) (sum(ma & mb) / as.double(un_cnt)) else 0.0
        }
        min_jaccards <- c(min_jaccards, min(jacc_g))
      }
    }
    out[[cv]] <- list(
      ari_cross = if (length(aris) > 0L) mean(aris) else 0.0,
      nmi_cross = if (length(nmis) > 0L) mean(nmis) else 0.0,
      soft_sim = if (length(soft_sims) > 0L) mean(soft_sims) else 0.0,
      min_jaccard = if (length(min_jaccards) > 0L) mean(min_jaccards) else 0.0
    )
  }
  out
}

.amd_v43_valleys_and_fcma <- function(X_win, per_c, c_values, p_star, m_star, d_eff = 4.0, huber_q = 0.99, seed = 2026L) {
  n_w <- nrow(X_win)
  n_val <- min(n_w, 720L)
  seed_base <- .amd_v43_derive_seed(seed, 0.0)
  idx_v <- if (n_w > n_val) {
    .amd_with_seed(.amd_v43_derive_seed(seed_base, 8888.0), sort.int(sample.int(n_w, size = n_val, replace = FALSE)))
  } else {
    seq_len(n_w)
  }
  Xv <- X_win[idx_v, , drop = FALSE]
  nr_v <- nrow(Xv)

  out <- vector("list", max(c_values))
  for (cv in c_values) {
    if (cv > max(2L, n_w %/% 4L)) {
      out[[cv]] <- list(
        v_min_fisher = 0.0, v_med_fisher = 0.0,
        v_min_bridge2d = 0.0, v_med_bridge2d = 0.0,
        fcma_amd_bal = 0.0, fcma_v_min_fisher = 0.0,
        unidentifiable_c = 1.0
      )
      next
    }
    V <- per_c[[cv]]$centers
    lbl <- per_c[[cv]]$lbl_win[idx_v]
    fb <- .amd_v43_pairwise_oos_fisher_and_bridge2d(Xv, V, lbl, c_val = cv, d_eff = d_eff, huber_q = huber_q, compute_2d_bridge = TRUE)

    V_fcma <- .amd_v43_fit_fcma_size_variable(Xv, c_val = cv, p_star = p_star, V_fcm = V, seed = .amd_v43_derive_seed(seed_base, 6100.0 + cv))
    U_fcma <- .amd_v43_memberships_and_obj(.amd_v43_squared_distances(Xv, V_fcma), p_star, m_star)$U
    lbl_f <- .amd_v43_hard_labels(U_fcma)
    u1_f <- U_fcma[seq_len(nr_v) + (lbl_f - 1L) * nr_v]
    cnt_f <- tabulate(lbl_f, nbins = cv)
    if (all(cnt_f >= 3L)) {
      rs_f <- vapply(seq_len(cv), function(g_i) sum(u1_f[lbl_f == g_i]), numeric(1L))
      pc_f <- pmax(0.0, (as.double(cv) * (rs_f / cnt_f) - 1.0) / as.double(cv - 1L))
      fcma_bal <- .amd_v43_clip(mean(pc_f), 0.0, 1.0)
      fb_fcma <- .amd_v43_pairwise_oos_fisher_and_bridge2d(Xv, V_fcma, lbl_f, c_val = cv, d_eff = d_eff, huber_q = huber_q, compute_2d_bridge = FALSE)
      fcma_vf_min <- fb_fcma[[1L]]
    } else {
      fcma_bal <- 0.0
      fcma_vf_min <- 0.0
    }

    out[[cv]] <- list(
      v_min_fisher = fb[[1L]], v_med_fisher = fb[[2L]],
      v_min_bridge2d = fb[[3L]], v_med_bridge2d = fb[[4L]],
      fcma_amd_bal = fcma_bal, fcma_v_min_fisher = fcma_vf_min,
      unidentifiable_c = 0.0
    )
  }
  out
}

.amd_v43_extract_candidate_features <- function(X, curve_v4 = NULL, cfg = NULL, seed = 2026L) {
  cfg <- .amd_v43_resolve_cfg(cfg)
  seed_base <- .amd_v43_derive_seed(seed, 0.0)
  if (is.null(curve_v4)) curve_v4 <- .amd_v43_compute_curve_core(X, cfg = cfg, seed = seed_base)

  n_full <- as.integer(curve_v4$n)
  c_values <- curve_v4$c_values
  c_max_actual <- as.integer(curve_v4$c_max)
  X_win <- curve_v4$X_win
  spec <- curve_v4$spectrum
  p_star <- spec$p_star
  m_star <- spec$m_star
  per_c <- curve_v4$per_c

  stab <- .amd_v43_cross_stability(X_win, c_values, p_star = p_star, m_star = m_star, cfg = cfg, seed = seed_base)
  valleys <- .amd_v43_valleys_and_fcma(
    X_win, per_c, c_values, p_star = p_star, m_star = m_star,
    d_eff = spec$d_eff_total, huber_q = cfg$huber_block_c_q, seed = seed_base
  )

  adj_ari <- numeric(c_max_actual)
  for (cv in c_values[-length(c_values)]) {
    adj_ari[[cv]] <- .amd_v43_adjusted_rand_score(per_c[[cv]]$lbl_win, per_c[[cv + 1L]]$lbl_win)
  }

  exc_arr <- vapply(c_values, function(cv) per_c[[cv]]$amd_excess, numeric(1L))
  bexc_bulk_arr <- vapply(c_values, function(cv) per_c[[cv]]$amd_bulk_excess, numeric(1L))
  mc_arr <- vapply(c_values, function(cv) per_c[[cv]]$amd_mc_evidence, numeric(1L))
  global_max_exc <- max(exc_arr)
  global_max_bulk_exc <- max(bexc_bulk_arr)
  global_max_mc_ev <- max(mc_arr)
  c_peak_exc <- c_values[[which.max(exc_arr)]]
  bulk_ratio <- .amd_v43_clip(spec$d_bulk / max(spec$d_eff_total, 1e-6), 0.0, 2.5)

  early_c <- c_values[seq_len(min(4L, length(c_values)))]
  max_early_valley <- max(vapply(early_c, function(cv) min(valleys[[cv]]$v_min_fisher, valleys[[cv]]$v_min_bridge2d), numeric(1L)))
  max_early_fcma_v <- max(vapply(early_c, function(cv) valleys[[cv]]$fcma_v_min_fisher, numeric(1L)))
  no_early_valley <- 1.0 - max_early_valley
  no_early_fcma_v <- 1.0 - max_early_fcma_v

  get_exc <- function(cq) if (cq <= 1L) 0.0 else per_c[[min(cq, c_max_actual)]]$amd_excess
  get_bulk_exc <- function(cq) if (cq <= 1L) 0.0 else per_c[[min(cq, c_max_actual)]]$amd_bulk_excess
  get_bal_exc <- function(cq) if (cq <= 1L) 0.0 else per_c[[min(cq, c_max_actual)]]$amd_bal_excess
  get_disp <- function(cq) if (cq <= 1L) 0.0 else per_c[[min(cq, c_max_actual)]]$gap_disp

  feat_mat <- matrix(0.0, nrow = c_max_actual, ncol = length(.amd_v43_feature_names),
                     dimnames = list(as.character(seq_len(c_max_actual)), .amd_v43_feature_names))

  for (cv in seq_len(c_max_actual)) {
    if (cv == 1L) {
      feat_mat[1L, ] <- c(
        1.0,
        -global_max_exc,
        -global_max_bulk_exc,
        no_early_valley,
        no_early_fcma_v,
        0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, -get_exc(2L), 0.0,
        0.0, -get_bulk_exc(2L),
        0.0, -get_bal_exc(2L),
        0.0, 0.0,
        global_max_exc,
        global_max_bulk_exc,
        global_max_mc_ev,
        tanh((1.0 - as.double(c_peak_exc)) / 2.5),
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 1.0, 0.0, 0.0,
        bulk_ratio,
        0.0
      )
    } else {
      pc <- per_c[[cv]]
      sc <- stab[[cv]]
      vc <- valleys[[cv]]
      c_next <- min(cv + 1L, c_max_actual)
      sn <- stab[[c_next]]
      vn <- valleys[[c_next]]

      exc_c <- get_exc(cv); exc_l <- get_exc(cv - 1L); exc_r <- get_exc(cv + 1L)
      bk_c <- get_bulk_exc(cv); bk_l <- get_bulk_exc(cv - 1L); bk_r <- get_bulk_exc(cv + 1L)
      bexc_c <- get_bal_exc(cv); bexc_l <- get_bal_exc(cv - 1L); bexc_r <- get_bal_exc(cv + 1L)
      disp_c <- get_disp(cv)

      v_joint <- min(vc$v_min_fisher, vc$v_min_bridge2d)
      min_soft_sc <- min(pc$soft_fracs) * cv
      min_hard_sc <- min(pc$hard_fracs) * cv
      n_min_full <- .amd_v43_n_min_admissible(n_full, cv)
      ghost <- if (
        min(pc$hard_counts) < n_min_full ||
        min(pc$hard_fracs) < cfg$pi_adm ||
        pc$degenerate_all_starts > 0.5 ||
        vc$unidentifiable_c > 0.5
      ) 1.0 else 0.0

      feat_mat[cv, ] <- c(
        0.0, 0.0, 0.0, no_early_valley, no_early_fcma_v,
        pc$amd, pc$amd_bal, pc$amd_min, pc$gap2, 1.0 - pc$h_norm,
        exc_c, bk_c, pc$amd_mc_evidence, pc$amd_z_pooled, bexc_c, disp_c,
        exc_c - exc_l, exc_c - exc_r, 2.0 * exc_c - exc_l - exc_r,
        bk_c - bk_l, bk_c - bk_r, bexc_c - bexc_l, bexc_c - bexc_r,
        disp_c - 0.5 * (get_disp(cv - 1L) + get_disp(cv + 1L)),
        exc_c / max(global_max_exc, 0.015),
        global_max_exc, global_max_bulk_exc, global_max_mc_ev,
        tanh((as.double(cv) - as.double(c_peak_exc)) / 2.5),
        sc$ari_cross, sc$nmi_cross, sc$soft_sim, sc$min_jaccard,
        if (cv < c_max_actual) (sc$ari_cross - sn$ari_cross) else 0.0,
        if (cv < c_max_actual) (sc$min_jaccard - sn$min_jaccard) else 0.0,
        pc$consensus_frac,
        vc$v_min_fisher, vc$v_med_fisher, vc$v_min_bridge2d, vc$v_med_bridge2d,
        v_joint,
        if (cv < c_max_actual) (vc$v_min_fisher - vn$v_min_fisher) else 0.0,
        if (cv < c_max_actual) (vc$v_min_bridge2d - vn$v_min_bridge2d) else 0.0,
        vc$fcma_amd_bal, vc$fcma_v_min_fisher,
        if (cv < c_max_actual) (vc$fcma_v_min_fisher - vn$fcma_v_min_fisher) else 0.0,
        if (cv >= 3L) adj_ari[[cv - 1L]] else 0.0,
        if (cv < c_max_actual) adj_ari[[cv]] else adj_ari[[c_max_actual - 1L]],
        min_soft_sc, min_hard_sc, ghost, vc$unidentifiable_c,
        bulk_ratio, pc$degeneracy_log_premium
      )
    }
  }

  list(
    candidates = seq_len(c_max_actual),
    feature_names = .amd_v43_feature_names,
    features = feat_mat,
    curve = curve_v4,
    stability = stab,
    valleys = valleys
  )
}
