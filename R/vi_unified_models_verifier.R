# Pure-R Native VI-UNIFIED-2.1.0: Exact-Gradient Negative-Binomial & Continuous
# Factor/Curved-Manifold Models and Strictly Non-Circular D -> V -> E Verifier.
# Zero external dependencies beyond base R (stats).

.vi_shape_min <- 0.25
.vi_shape_max <- 250.0

.vi_cache_env <- new.env(parent = emptyenv())

.vi_deterministic_seed <- function(tag, seed_offset = 0L) {
  # Pure-R deterministic 31-bit FNV-1a + Murmur3 finalizer hash on UTF-8 bytes
  bytes <- as.integer(charToRaw(enc2utf8(as.character(tag))))
  h <- 2166136261.0
  for (b in bytes) {
    # 32-bit XOR via bitwXor on signed 32-bit representation
    hi <- as.integer(if (h >= 2147483648.0) h - 4294967296.0 else h)
    x <- bitwXor(hi, b)
    xu <- if (x < 0L) (as.double(x) + 4294967296.0) else as.double(x)
    # Multiply by 16777619 mod 2^32 using 16-bit split to avoid 53-bit overflow
    lo16 <- xu %% 65536.0
    hi16 <- floor(xu / 65536.0)
    prod_lo <- lo16 * 16777619.0
    prod_hi <- ((hi16 * 16777619.0) %% 65536.0) * 65536.0
    h <- (prod_lo + prod_hi) %% 4294967296.0
  }
  out <- as.integer((floor(h) + as.double(seed_offset)) %% 2147483646.0) + 1L
  out
}

.vi_optim_lbfgsb <- function(par, eval_fn_gr, lower, upper, maxit = 100L,
                             ftol = 1e-9, pgtol = 1e-4) {
  memo <- new.env(parent = emptyenv())
  get_both <- function(p) {
    if (!is.null(memo$par) && identical(p, memo$par)) {
      return(memo$res)
    }
    res <- eval_fn_gr(p)
    memo$par <- p
    memo$res <- res
    res
  }
  fn <- function(p) get_both(p)$val
  gr <- function(p) get_both(p)$grad
  factr <- max(ftol / .Machine$double.eps, 10.0)
  opt <- stats::optim(
    par = par, fn = fn, gr = gr, method = "L-BFGS-B",
    lower = lower, upper = upper,
    control = list(maxit = as.integer(maxit), factr = factr, pgtol = pgtol, lmm = 15L)
  )
  list(par = opt$par, value = opt$value, nit = as.integer(opt$counts[["gradient"]]),
       conv_code = as.integer(opt$convergence))
}

.vi_gh_1d <- function(m) {
  # Golub-Welsch for probabilists' Hermite weight (2*pi)^(-1/2) exp(-t^2 / 2)
  m <- as.integer(m)
  if (m <= 1L) return(list(t = 0.0, lw = 0.0))
  k <- seq_len(m - 1L)
  b <- sqrt(as.double(k))
  J <- matrix(0.0, nrow = m, ncol = m)
  J[cbind(k, k + 1L)] <- b
  J[cbind(k + 1L, k)] <- b
  eig <- eigen(J, symmetric = TRUE)
  ord <- order(eig$values)
  t1 <- eig$values[ord]
  w1 <- pmax(eig$vectors[1L, ord]^2, 1e-300)
  list(t = t1, lw = log(w1))
}

.vi_gh_tensor_nodes <- function(d, m) {
  d <- as.integer(d); m <- as.integer(m)
  key <- paste0("gh_", d, "_", m)
  if (!is.null(.vi_cache_env[[key]])) return(.vi_cache_env[[key]])

  if (m == -5L && d %in% c(2L, 3L)) {
    r <- sqrt(3.0)
    pts <- list(numeric(d))
    wts <- c(if (d == 2L) (4.0 / 9.0) else (1.0 / 3.0))
    w1 <- if (d == 2L) (1.0 / 9.0) else (1.0 / 18.0)
    for (u in seq_len(d)) {
      for (s1 in c(-r, r)) {
        v <- numeric(d); v[[u]] <- s1
        pts[[length(pts) + 1L]] <- v
        wts <- c(wts, w1)
      }
    }
    w2 <- 1.0 / 36.0
    for (u in seq_len(d - 1L)) {
      for (v_idx in (u + 1L):d) {
        for (s1 in c(-r, r)) {
          for (s2 in c(-r, r)) {
            vec <- numeric(d); vec[[u]] <- s1; vec[[v_idx]] <- s2
            pts[[length(pts) + 1L]] <- vec
            wts <- c(wts, w2)
          }
        }
      }
    }
    res <- list(t = do.call(rbind, pts), lw = log(wts))
    .vi_cache_env[[key]] <- res
    return(res)
  }

  g1 <- .vi_gh_1d(m)
  if (d == 1L) {
    res <- list(t = matrix(g1$t, ncol = 1L), lw = g1$lw)
    .vi_cache_env[[key]] <- res
    return(res)
  }
  # Match C-order meshgrid(indexing='ij'): last dimension varies fastest
  idx_grid <- as.matrix(rev(expand.grid(rep(list(seq_len(m)), d))))
  storage.mode(idx_grid) <- "integer"
  t_mat <- matrix(g1$t[idx_grid], nrow = nrow(idx_grid), ncol = d)
  lw_vec <- rowSums(matrix(g1$lw[idx_grid], nrow = nrow(idx_grid), ncol = d))
  res <- list(t = t_mat, lw = lw_vec)
  .vi_cache_env[[key]] <- res
  res
}

.vi_orthonormal_curve_constants <- function() {
  if (!is.null(.vi_cache_env$orth_const)) return(.vi_cache_env$orth_const)
  gh <- .vi_gh_tensor_nodes(1L, 128L)
  z <- gh$t[, 1L]
  w <- exp(gh$lw)
  th <- tanh(z)
  alpha1 <- sum(w * z * th)
  r2 <- th - alpha1 * z
  sigma2 <- sqrt(sum(w * r2 * r2))
  sq <- sqrt(1.0 + z * z)
  mu3 <- sum(w * sq)
  r3 <- sq - mu3
  sigma3 <- sqrt(sum(w * r3 * r3))
  res <- c(alpha1 = alpha1, sigma2 = sigma2, mu3 = mu3, sigma3 = sigma3)
  .vi_cache_env$orth_const <- res
  res
}

.vi_curve_grid <- function(m, bound = 7.5) {
  m <- as.integer(m)
  key <- paste0("cg_", m, "_", bound)
  if (!is.null(.vi_cache_env[[key]])) return(.vi_cache_env[[key]])
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  mu3 <- oc[["mu3"]]; sigma3 <- oc[["sigma3"]]
  gl <- .amd_v43_gauss_legendre(m)
  z <- bound * gl$x
  th_z <- tanh(z)
  F_mat <- cbind(
    rep(1.0, m),
    z,
    (th_z - alpha1 * z) / sigma2,
    (sqrt(1.0 + z * z) - mu3) / sigma3
  )
  G_mat <- cbind(
    rep(0.0, m),
    rep(1.0, m),
    ((1.0 - th_z * th_z) - alpha1) / sigma2,
    (z / sqrt(1.0 + z * z)) / sigma3
  )
  lw <- log(bound * gl$w) - 0.5 * z * z - 0.5 * log(2.0 * pi)
  res <- list(z = z, F = F_mat, G = G_mat, lw = lw)
  .vi_cache_env[[key]] <- res
  res
}

.vi_curve2d_legendre_grid <- function(m1d, bound = 6.2) {
  m1d <- as.integer(m1d)
  key <- paste0("cg2d_", m1d, "_", bound)
  if (!is.null(.vi_cache_env[[key]])) return(.vi_cache_env[[key]])
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  gl <- .amd_v43_gauss_legendre(m1d)
  z1d <- bound * gl$x
  lw1 <- log(bound * gl$w) - 0.5 * (z1d * z1d) - 0.5 * log(2.0 * pi)
  lw1 <- lw1 - .amd_v43_logsumexp(lw1)
  f2_1d <- (tanh(z1d) - alpha1 * z1d) / sigma2
  i1 <- rep(seq_len(m1d), each = m1d)
  i2 <- rep.int(seq_len(m1d), times = m1d)
  F2 <- cbind(1.0, z1d[i1], f2_1d[i1], z1d[i2], f2_1d[i2])
  lw2 <- lw1[i1] + lw1[i2]
  res <- list(F2 = F2, lw2 = lw2)
  .vi_cache_env[[key]] <- res
  res
}

.vi_fast_row_max <- function(M) {
  nr <- nrow(M)
  if (ncol(M) == 1L) return(as.double(M[, 1L]))
  M[seq_len(nr) + (max.col(M, ties.method = "first") - 1L) * nr]
}

.vi_row_logsumexp <- function(M) {
  mx <- .vi_fast_row_max(M)
  mx + log(rowSums(exp(M - mx)))
}

.vi_nb_point <- function(Y, eta, shape) {
  n <- nrow(Y); p <- ncol(Y)
  log_sh_v <- log(shape)
  log_sh <- matrix(rep(log_sh_v, each = n), nrow = n, ncol = p)
  sh_mat <- matrix(rep(shape, each = n), nrow = n, ncol = p)
  delta <- .amd_v43_clip(eta - log_sh, -35.0, 35.0)
  u <- exp(delta)
  l1p <- log1p(u)
  den <- log_sh + l1p
  inv_1pu <- 1.0 / (1.0 + u)
  ratio <- 1.0 - inv_1pu
  y_plus_sh <- Y + sh_mat
  ll <- lgamma(y_plus_sh) - lgamma(sh_mat) - lgamma(Y + 1.0) - sh_mat * l1p + Y * (delta - l1p)
  de <- Y - y_plus_sh * ratio
  dh <- sh_mat * (digamma(y_plus_sh) - digamma(sh_mat) + log_sh + 1.0 - den - y_plus_sh * (inv_1pu / sh_mat))
  curv <- y_plus_sh * ratio * inv_1pu
  list(ll = ll, de = de, dh = dh, curv = curv)
}

.vi_select_pivots <- function(Y, offset, d) {
  d <- as.integer(d)
  if (d <= 0L) return(integer(0L))
  L <- sweep(log(Y + 0.5), 1L, offset, "-")
  R <- sweep(L, 2L, colMeans(L), "-")
  p <- ncol(Y)
  pivs <- integer(0L)
  for (step_i in seq_len(min(d, p))) {
    norms <- colSums(R * R)
    if (length(pivs) > 0L) norms[pivs] <- -1.0
    j <- which.max(norms)
    pivs <- c(pivs, j)
    u <- R[, j]
    un <- sum(u * u)
    if (un > 1e-15) {
      R <- R - outer(u, as.double(crossprod(u, R)) / un)
    }
  }
  pivs
}

.vi_b_free_mask <- function(p, d, pivots) {
  mask <- matrix(TRUE, nrow = p, ncol = d)
  if (d >= 2L && length(pivots) >= 1L) {
    for (u in seq_len(min(length(pivots), d - 1L))) {
      for (v in (u + 1L):d) {
        mask[pivots[[u]], v] <- FALSE
      }
    }
  }
  mask
}

.vi_unpack_nb <- function(theta, p, k, d, free_mask) {
  a <- matrix(theta[seq_len(k * p)], nrow = k, ncol = p, byrow = TRUE)
  at <- k * p
  B <- matrix(0.0, nrow = p, ncol = d)
  if (d > 0L) {
    n_b <- sum(free_mask)
    if (n_b > 0L) {
      B[free_mask] <- theta[(at + 1L):(at + n_b)]
      at <- at + n_b
    }
  }
  if (k > 1L) {
    logits <- c(0.0, theta[(at + 1L):(at + k - 1L)])
    at <- at + k - 1L
    lw <- logits - .amd_v43_logsumexp(logits)
  } else {
    lw <- 0.0
  }
  sh <- exp(theta[(at + 1L):(at + p)])
  list(a = a, B = B, lw = lw, sh = sh)
}

.vi_nb_prior_penalty <- function(theta, p, k, d, free_mask, n) {
  nt <- length(theta)
  g <- numeric(nt)
  idx_h <- (nt - p + 1L):nt
  h <- theta[idx_h] - log(10.0)
  val <- 0.5 * sum(h * h) / (9.0 * n)
  g[idx_h] <- h / (9.0 * n)
  if (d > 0L) {
    n_b <- sum(free_mask)
    if (n_b > 0L) {
      idx_b <- (k * p + 1L):(k * p + n_b)
      bv <- theta[idx_b]
      val <- val + 0.5 * sum(bv * bv) / (6.25 * n)
      g[idx_b] <- bv / (6.25 * n)
    }
  }
  list(val = val, grad = g)
}

.vi_solve_and_chol_batched <- function(curv, B, grad = NULL) {
  # Vectorized SPD solve H^{-1} grad and lower Cholesky L (L L^T = H^{-1}) for d in 1..3
  n <- nrow(curv)
  d <- ncol(B)
  if (d == 1L) {
    h11 <- as.double(curv %*% (B[, 1L]^2)) + 1.0
    s11 <- 1.0 / pmax(h11, 1e-12)
    step <- if (!is.null(grad)) matrix(grad[, 1L] * s11, ncol = 1L) else NULL
    L <- array(sqrt(s11), dim = c(n, 1L, 1L))
    return(list(step = step, L = L))
  }
  if (d == 2L) {
    b1 <- B[, 1L]; b2 <- B[, 2L]
    h11 <- as.double(curv %*% (b1 * b1)) + 1.0
    h12 <- as.double(curv %*% (b1 * b2))
    h22 <- as.double(curv %*% (b2 * b2)) + 1.0
    det <- pmax(h11 * h22 - h12 * h12, 1e-12)
    s11 <- h22 / det
    s12 <- -h12 / det
    s22 <- h11 / det
    step <- if (!is.null(grad)) {
      cbind(s11 * grad[, 1L] + s12 * grad[, 2L], s12 * grad[, 1L] + s22 * grad[, 2L])
    } else NULL
    l11 <- sqrt(pmax(s11, 1e-12))
    l21 <- s12 / l11
    l22 <- sqrt(pmax(s22 - l21 * l21, 1e-12))
    L <- array(0.0, dim = c(n, 2L, 2L))
    L[, 1L, 1L] <- l11
    L[, 2L, 1L] <- l21
    L[, 2L, 2L] <- l22
    return(list(step = step, L = L))
  }
  # d == 3L: exact vectorized 3x3 cofactor inverse + lower Cholesky
  b1 <- B[, 1L]; b2 <- B[, 2L]; b3 <- B[, 3L]
  a <- as.double(curv %*% (b1 * b1)) + 1.0
  b <- as.double(curv %*% (b2 * b2)) + 1.0
  cc <- as.double(curv %*% (b3 * b3)) + 1.0
  dd <- as.double(curv %*% (b1 * b2))
  e <- as.double(curv %*% (b1 * b3))
  f <- as.double(curv %*% (b2 * b3))

  c11 <- b * cc - f * f
  c12 <- e * f - cc * dd
  c13 <- dd * f - b * e
  c22 <- a * cc - e * e
  c23 <- dd * e - a * f
  c33 <- a * b - dd * dd
  det <- pmax(a * c11 + dd * c12 + e * c13, 1e-12)

  s11 <- c11 / det; s12 <- c12 / det; s13 <- c13 / det
  s22 <- c22 / det; s23 <- c23 / det; s33 <- c33 / det

  step <- if (!is.null(grad)) {
    g1 <- grad[, 1L]; g2 <- grad[, 2L]; g3 <- grad[, 3L]
    cbind(
      s11 * g1 + s12 * g2 + s13 * g3,
      s12 * g1 + s22 * g2 + s23 * g3,
      s13 * g1 + s23 * g2 + s33 * g3
    )
  } else NULL

  l11 <- sqrt(pmax(s11, 1e-12))
  l21 <- s12 / l11
  l31 <- s13 / l11
  l22 <- sqrt(pmax(s22 - l21 * l21, 1e-12))
  l32 <- (s23 - l31 * l21) / l22
  l33 <- sqrt(pmax(s33 - l31 * l31 - l32 * l32, 1e-12))

  L <- array(0.0, dim = c(n, 3L, 3L))
  L[, 1L, 1L] <- l11
  L[, 2L, 1L] <- l21; L[, 2L, 2L] <- l22
  L[, 3L, 1L] <- l31; L[, 3L, 2L] <- l32; L[, 3L, 3L] <- l33
  list(step = step, L = L)
}

.vi_posterior_mode_nb <- function(Y, offset, ak, B, shape) {
  n <- nrow(Y); d <- ncol(B)
  z <- matrix(0.0, nrow = n, ncol = d)
  base_eta <- outer(offset, ak, "+")

  for (it in seq_len(45L)) {
    pt <- .vi_nb_point(Y, base_eta + tcrossprod(z, B), shape)
    grad <- pt$de %*% B - z
    if (max(abs(grad)) < 1e-6) break
    step <- .vi_solve_and_chol_batched(pt$curv, B, grad)$step
    old_obj <- rowSums(pt$ll) - 0.5 * rowSums(z * z)
    scale <- rep(1.0, n)
    zz <- z
    for (ls in seq_len(15L)) {
      zz <- z + step * scale
      new_ll <- .vi_nb_point(Y, base_eta + tcrossprod(zz, B), shape)$ll
      new_obj <- rowSums(new_ll) - 0.5 * rowSums(zz * zz)
      bad <- new_obj < (old_obj - 1e-10)
      if (!any(bad)) break
      scale[bad] <- scale[bad] * 0.5
    }
    z <- zz
    if (max(abs(step * scale)) < 1e-7) break
  }
  pt_f <- .vi_nb_point(Y, base_eta + tcrossprod(z, B), shape)
  L <- .vi_solve_and_chol_batched(pt_f$curv, B, NULL)$L
  list(z = z, L = L)
}

.vi_build_fixed_proposal_cache <- function(Y, offset, a, B, sh, m) {
  d <- ncol(B)
  if (d == 0L) return(list())
  gh <- .vi_gh_tensor_nodes(d, m)
  t_nodes <- gh$t
  lw <- gh$lw
  Q <- nrow(t_nodes)
  half_t2 <- 0.5 * rowSums(t_nodes * t_nodes)
  n <- nrow(Y)
  k <- nrow(a)
  caches <- vector("list", k)

  for (k_idx in seq_len(k)) {
    pm <- .vi_posterior_mode_nb(Y, offset, a[k_idx, ], B, sh)
    z0 <- pm$z
    L <- pm$L
    logdet <- numeric(n)
    for (r_i in seq_len(d)) logdet <- logdet + log(L[, r_i, r_i])

    # Store per-quadrature-node (n x d) matrix list zq_list[[q]] and (n x Q) gamma matrix
    zq_list <- vector("list", Q)
    gamma <- matrix(0.0, nrow = n, ncol = Q)
    for (q in seq_len(Q)) {
      tq <- t_nodes[q, ]
      # L_i %*% tq across all n rows:
      lt <- matrix(0.0, nrow = n, ncol = d)
      for (r_col in seq_len(d)) {
        if (tq[[r_col]] != 0.0) {
          lt[, r_col:d] <- lt[, r_col:d, drop = FALSE] + L[, r_col:d, r_col, drop = FALSE][, , 1L] * tq[[r_col]]
        }
      }
      z_q <- z0 + lt
      zq_list[[q]] <- z_q
      gamma[, q] <- logdet + half_t2[[q]] - 0.5 * rowSums(z_q * z_q) + lw[[q]]
    }
    caches[[k_idx]] <- list(zq_list = zq_list, gamma = gamma)
  }
  caches
}

.vi_eval_nb_fixed_cache <- function(theta, Y, offset, k, d, free_mask, caches, gradient = TRUE) {
  n <- nrow(Y); p <- ncol(Y)
  up <- .vi_unpack_nb(theta, p, k, d, free_mask)
  a <- up$a; B <- up$B; lw <- up$lw; sh <- up$sh
  log_sh_v <- log(sh)
  log_sh <- matrix(rep(log_sh_v, each = n), nrow = n, ncol = p)
  sh_mat <- matrix(rep(sh, each = n), nrow = n, ncol = p)

  y_plus_sh <- Y + sh_mat
  const_sum <- rowSums(lgamma(y_plus_sh) - lgamma(sh_mat) - lgamma(Y + 1.0))
  if (gradient) {
    dig_diff <- digamma(y_plus_sh) - digamma(sh_mat) + log_sh + 1.0
  }

  comp_scores <- matrix(0.0, nrow = n, ncol = k)
  comp_ga <- if (gradient) vector("list", k) else NULL
  comp_gB <- if (gradient && d > 0L) vector("list", k) else NULL
  comp_gh <- if (gradient) vector("list", k) else NULL

  if (d == 0L) {
    for (k_idx in seq_len(k)) {
      eta <- outer(offset, a[k_idx, ], "+")
      delta <- .amd_v43_clip(eta - log_sh, -35.0, 35.0)
      u <- exp(delta)
      l1p <- log1p(u)
      comp_scores[, k_idx] <- const_sum + rowSums(-sh_mat * l1p + Y * (delta - l1p))
      if (gradient) {
        inv_1pu <- 1.0 / (1.0 + u)
        ratio <- 1.0 - inv_1pu
        comp_ga[[k_idx]] <- Y - y_plus_sh * ratio
        comp_gh[[k_idx]] <- sh_mat * (dig_diff - (log_sh + l1p) - y_plus_sh * (inv_1pu / sh_mat))
      }
    }
  } else {
    for (k_idx in seq_len(k)) {
      zq_list <- caches[[k_idx]]$zq_list
      gam <- caches[[k_idx]]$gamma
      Q <- ncol(gam)
      ak <- a[k_idx, ]
      base_delta <- outer(offset, ak - log_sh_v, "+")

      terms <- matrix(0.0, nrow = n, ncol = Q)
      u_list <- if (gradient) vector("list", Q) else NULL
      l1p_list <- if (gradient) vector("list", Q) else NULL

      for (q in seq_len(Q)) {
        delta_q <- .amd_v43_clip(base_delta + tcrossprod(zq_list[[q]], B), -35.0, 35.0)
        u_q <- exp(delta_q)
        l1p_q <- log1p(u_q)
        terms[, q] <- const_sum + rowSums(-sh_mat * l1p_q + Y * (delta_q - l1p_q)) + gam[, q]
        if (gradient) {
          u_list[[q]] <- u_q
          l1p_list[[q]] <- l1p_q
        }
      }
      sc <- .vi_row_logsumexp(terms)
      comp_scores[, k_idx] <- sc

      if (gradient) {
        w_mat <- exp(terms - sc)
        ga_k <- matrix(0.0, nrow = n, ncol = p)
        gh_k <- matrix(0.0, nrow = n, ncol = p)
        gB_cols <- replicate(d, matrix(0.0, nrow = n, ncol = p), simplify = FALSE)

        for (q in seq_len(Q)) {
          wq <- w_mat[, q]
          inv_1pu <- 1.0 / (1.0 + u_list[[q]])
          de_q <- (Y - y_plus_sh * (1.0 - inv_1pu)) * wq
          ga_k <- ga_k + de_q
          zq_m <- zq_list[[q]]
          for (r_dim in seq_len(d)) {
            gB_cols[[r_dim]] <- gB_cols[[r_dim]] + de_q * zq_m[, r_dim]
          }
          den_q <- log_sh + l1p_list[[q]]
          dh_q <- sh_mat * (dig_diff - den_q - y_plus_sh * (inv_1pu / sh_mat))
          gh_k <- gh_k + dh_q * wq
        }
        comp_ga[[k_idx]] <- ga_k
        comp_gB[[k_idx]] <- gB_cols
        comp_gh[[k_idx]] <- gh_k
      }
    }
  }

  logs <- sweep(comp_scores, 2L, lw, "+")
  tot <- .vi_row_logsumexp(logs)
  resp <- exp(logs - tot)
  if (!gradient) {
    return(list(tot = tot, resp = resp))
  }

  ga_mat <- matrix(0.0, nrow = k, ncol = p)
  gh_mean <- numeric(p)
  for (j in seq_len(k)) {
    rj <- resp[, j]
    ga_mat[j, ] <- colSums(comp_ga[[j]] * rj) / as.double(n)
    gh_mean <- gh_mean + colSums(comp_gh[[j]] * rj) / as.double(n)
  }
  if (d > 0L) {
    gB_mat <- matrix(0.0, nrow = p, ncol = d)
    for (j in seq_len(k)) {
      rj <- resp[, j]
      for (r_dim in seq_len(d)) {
        gB_mat[, r_dim] <- gB_mat[, r_dim] + colSums(comp_gB[[j]][[r_dim]] * rj) / as.double(n)
      }
    }
    gB_vec <- gB_mat[free_mask]
  } else {
    gB_vec <- numeric(0L)
  }
  gw_vec <- if (k > 1L) (colMeans(resp)[-1L] - exp(lw)[-1L]) else numeric(0L)
  grad <- c(as.double(t(ga_mat)), gB_vec, gw_vec, gh_mean)
  list(val = mean(tot), grad = grad)
}

.vi_rank_cols_01 <- function(M) {
  n <- nrow(M); p <- ncol(M)
  out <- matrix(0.0, nrow = n, ncol = p)
  denom <- as.double(n) + 1.0
  for (j in seq_len(p)) {
    out[, j] <- rank(M[, j], ties.method = "average") / denom
  }
  out
}

.vi_init_nb <- function(Y, offset, k, d, pivots, free_mask, init_kind, seed_val) {
  n <- nrow(Y); p <- ncol(Y)
  exp_off <- exp(offset)
  Y_norm <- Y / exp_off

  labels <- if (k == 1L) {
    rep(1L, n)
  } else {
    Z <- if (identical(init_kind, "rank")) {
      .vi_rank_cols_01(Y_norm)
    } else {
      Lz <- log(Y_norm + 0.5)
      sd_v <- apply(Lz, 2L, stats::sd)
      sweep(sweep(Lz, 2L, colMeans(Lz), "-"), 2L, ifelse(sd_v > 1e-12, sd_v, 1.0), "/")
    }
    Z_km <- if (p > 12L) {
      sv <- svd(sweep(Z, 2L, colMeans(Z), "-"), nv = 0L)
      r_s <- min(k + 1L, ncol(sv$u))
      sweep(sv$u[, seq_len(r_s), drop = FALSE], 2L, sv$d[seq_len(r_s)], "*")
    } else {
      Z
    }
    .vi_kmeans_pp(Z_km, k, n_init = 5L, seed = as.integer(seed_val %% 2147483647))
  }

  mu <- matrix(0.0, nrow = k, ncol = p)
  global_mean <- pmax(colMeans(Y_norm), 0.015)
  for (j in seq_len(k)) {
    mj <- which(labels == j)
    if (length(mj) >= 3L) {
      mu[j, ] <- pmax(colMeans(Y_norm[mj, , drop = FALSE]), 0.015)
    } else {
      mu[j, ] <- global_mean * (1.0 + 0.05 * ((j - 1L) - 0.5 * k))
    }
  }

  fitted_cell_mu <- mu[labels, , drop = FALSE] * exp_off
  extra <- colMeans((Y - fitted_cell_mu)^2 - Y)
  avg_y <- pmax(colMeans(Y), 0.02)
  sh <- .amd_v43_clip((avg_y * avg_y) / pmax(extra, 1e-4), max(.vi_shape_min * 1.5, 0.5), .vi_shape_max * 0.9)

  if (d > 0L) {
    res <- log(Y + 0.5) - (log(mu[labels, , drop = FALSE]) + offset)
    res <- sweep(res, 2L, colMeans(res), "-")
    sv <- svd(res, nu = 0L)
    d_eff <- min(d, ncol(sv$v))
    B <- matrix(0.0, nrow = p, ncol = d)
    B[, seq_len(d_eff)] <- sweep(sv$v[, seq_len(d_eff), drop = FALSE], 2L,
                                 pmin(sv$d[seq_len(d_eff)] / sqrt(max(n - 1L, 1L)), 0.9), "*")
    if (length(pivots) == d && d >= 2L) {
      Bp <- B[pivots, , drop = FALSE]
      Q_orth <- qr.Q(qr(t(Bp)), complete = TRUE)
      B <- B %*% Q_orth
    }
    B <- .amd_v43_clip(B, -1.5, 1.5)
    B[!free_mask] <- 0.0
  } else {
    B <- matrix(0.0, nrow = p, ncol = 0L)
  }

  b2_half <- if (d > 0L) (0.5 * rowSums(B * B)) else numeric(p)
  a <- .amd_v43_clip(sweep(log(mu), 2L, b2_half, "-"), -10.5, 8.5)
  cnts <- pmax(as.double(tabulate(labels, nbins = k)), 1.0)
  w <- cnts / sum(cnts)
  logits <- if (k > 1L) .amd_v43_clip(log(w[-1L] / w[[1L]]), -4.0, 4.0) else numeric(0L)
  c(as.double(t(a)), if (d > 0L) B[free_mask] else numeric(0L), logits, log(sh))
}

.vi_fit_nb_factor <- function(Y, offset, k, d, init_kind = "raw", seed_val = 101L,
                              maxiter_stage1 = 65L, maxiter_stage2 = 75L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Y); p <- ncol(Y)
  k <- as.integer(k)
  d_actual <- as.integer(min(d, max(p - 1L, 0L)))
  pivots <- .vi_select_pivots(Y, offset, d_actual)
  free_mask <- .vi_b_free_mask(p, d_actual, pivots)
  n_b <- sum(free_mask)

  theta0 <- .vi_init_nb(Y, offset, k, d_actual, pivots, free_mask, init_kind, seed_val)
  lo_b <- c(rep(-12.0, k * p), rep(-2.8, n_b), rep(-5.5, max(k - 1L, 0L)), rep(log(.vi_shape_min), p))
  hi_b <- c(rep(10.0, k * p), rep(2.8, n_b), rep(5.5, max(k - 1L, 0L)), rep(log(.vi_shape_max), p))

  m_train <- if (d_actual == 1L) 9L else if (d_actual %in% c(2L, 3L)) -5L else 4L
  m_eval_low <- if (d_actual == 1L) 11L else 7L
  m_eval_high <- if (d_actual == 1L) 17L else if (d_actual == 2L) 11L else 9L

  if (d_actual == 0L) {
    obj0 <- function(th) {
      ev <- .vi_eval_nb_fixed_cache(th, Y, offset, k, 0L, free_mask, list(), TRUE)
      pen <- .vi_nb_prior_penalty(th, p, k, 0L, free_mask, n)
      list(val = -ev$val + pen$val, grad = -ev$grad + pen$grad)
    }
    opt <- .vi_optim_lbfgsb(theta0, obj0, lo_b, hi_b, maxit = maxiter_stage1 + maxiter_stage2, ftol = 1e-7, pgtol = 1e-4)
    if (opt$conv_code != 0L && (maxiter_stage1 + maxiter_stage2) >= 50L) {
      opt <- .vi_optim_lbfgsb(opt$par, obj0, lo_b, hi_b, maxit = 150L, ftol = 1e-8, pgtol = 1e-4)
    }
    th_hat <- opt$par
    opt_conv <- isTRUE(opt$conv_code == 0L)
    ev_c <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, 0L, free_mask, list(), TRUE)
    pen_c <- .vi_nb_prior_penalty(th_hat, p, k, 0L, free_mask, n)
    proj <- th_hat - .amd_v43_clip(th_hat + ev_c$grad - pen_c$grad, lo_b, hi_b)
    ll_vec <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, 0L, free_mask, list(), FALSE)$tot
    prec_max <- 0.0; prec_mean <- 0.0
    nit_tot <- opt$nit
  } else {
    up0 <- .vi_unpack_nb(theta0, p, k, d_actual, free_mask)
    caches <- .vi_build_fixed_proposal_cache(Y, offset, up0$a, up0$B, up0$sh, m_train)
    make_obj <- function(caches_ref) {
      function(th) {
        ev <- .vi_eval_nb_fixed_cache(th, Y, offset, k, d_actual, free_mask, caches_ref, TRUE)
        pen <- .vi_nb_prior_penalty(th, p, k, d_actual, free_mask, n)
        list(val = -ev$val + pen$val, grad = -ev$grad + pen$grad)
      }
    }
    opt1 <- .vi_optim_lbfgsb(theta0, make_obj(caches), lo_b, hi_b, maxit = maxiter_stage1, ftol = 1e-9, pgtol = 1.5e-4)
    up1 <- .vi_unpack_nb(opt1$par, p, k, d_actual, free_mask)
    caches2 <- .vi_build_fixed_proposal_cache(Y, offset, up1$a, up1$B, up1$sh, m_train)
    opt2 <- .vi_optim_lbfgsb(opt1$par, make_obj(caches2), lo_b, hi_b, maxit = maxiter_stage2, ftol = 1e-10, pgtol = 8e-5)
    nit_tot <- opt1$nit + opt2$nit
    if (opt2$conv_code != 0L && maxiter_stage2 >= 40L) {
      up2 <- .vi_unpack_nb(opt2$par, p, k, d_actual, free_mask)
      caches2 <- .vi_build_fixed_proposal_cache(Y, offset, up2$a, up2$B, up2$sh, m_train)
      opt3 <- .vi_optim_lbfgsb(opt2$par, make_obj(caches2), lo_b, hi_b, maxit = 260L, ftol = 1e-10, pgtol = 8e-5)
      nit_tot <- nit_tot + opt3$nit
      opt2 <- opt3
    }
    th_hat <- opt2$par
    opt_conv <- isTRUE(opt2$conv_code == 0L)

    ev_c <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, d_actual, free_mask, caches2, TRUE)
    pen_c <- .vi_nb_prior_penalty(th_hat, p, k, d_actual, free_mask, n)
    proj <- th_hat - .amd_v43_clip(th_hat + ev_c$grad - pen_c$grad, lo_b, hi_b)

    upf <- .vi_unpack_nb(th_hat, p, k, d_actual, free_mask)
    if (k == 1L && d_actual >= 2L) {
      c_low <- .vi_build_fixed_proposal_cache(Y, offset, upf$a, upf$B, upf$sh, m_eval_low)
      ll_vec <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, d_actual, free_mask, c_low, FALSE)$tot
      prec_max <- 0.0; prec_mean <- 0.0
    } else {
      c_low <- .vi_build_fixed_proposal_cache(Y, offset, upf$a, upf$B, upf$sh, m_eval_low)
      c_high <- .vi_build_fixed_proposal_cache(Y, offset, upf$a, upf$B, upf$sh, m_eval_high)
      ll_low <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, d_actual, free_mask, c_low, FALSE)$tot
      ll_vec <- .vi_eval_nb_fixed_cache(th_hat, Y, offset, k, d_actual, free_mask, c_high, FALSE)$tot
      df <- abs(ll_vec - ll_low)
      prec_max <- max(df); prec_mean <- mean(df)
    }
  }

  pg_norm <- max(abs(proj))
  train_ll <- sum(ll_vec)
  n_params <- length(theta0)
  list(
    kind = "nb_loglinear_factor",
    theta = th_hat,
    p = p, k = k, d = d_actual,
    pivots = pivots, free_mask = free_mask, init = init_kind,
    parameters = n_params,
    train_loglik = train_ll,
    bic = -2.0 * train_ll + n_params * log(as.double(n)),
    converged = isTRUE(opt_conv || pg_norm < 0.005),
    projected_gradient = pg_norm,
    precision_passed = isTRUE(prec_max < 0.025 && prec_mean < 0.0025),
    precision_max = prec_max, precision_mean = prec_mean,
    nodes_fit = if (d_actual > 0L) m_eval_low else 1L,
    nodes_check = if (d_actual > 0L) m_eval_high else 1L,
    iterations = nit_tot,
    seconds = proc.time()[["elapsed"]] - t0
  )
}

.vi_predict_nb_factor <- function(Y, offset, model) {
  th <- model$theta
  p <- model$p; k <- model$k; d <- model$d
  free_mask <- model$free_mask
  if (d == 0L) {
    ev <- .vi_eval_nb_fixed_cache(th, Y, offset, k, 0L, free_mask, list(), FALSE)
    return(list(scores = ev$tot, resp = ev$resp, check = list(passed = TRUE, maximum = 0.0, mean = 0.0)))
  }
  up <- .vi_unpack_nb(th, p, k, d, free_mask)
  c_low <- .vi_build_fixed_proposal_cache(Y, offset, up$a, up$B, up$sh, model$nodes_fit)
  c_high <- .vi_build_fixed_proposal_cache(Y, offset, up$a, up$B, up$sh, model$nodes_check)
  s_low <- .vi_eval_nb_fixed_cache(th, Y, offset, k, d, free_mask, c_low, FALSE)$tot
  ev_h <- .vi_eval_nb_fixed_cache(th, Y, offset, k, d, free_mask, c_high, FALSE)
  df <- abs(ev_h$tot - s_low)
  list(
    scores = ev_h$tot,
    resp = ev_h$resp,
    check = list(passed = isTRUE(max(df) < 0.025 && mean(df) < 0.0025), maximum = max(df), mean = mean(df))
  )
}

.vi_expected_zeros_nb <- function(offset, model, order = 64L) {
  up <- .vi_unpack_nb(model$theta, model$p, model$k, model$d, model$free_mask)
  a <- up$a; B <- up$B; wk <- exp(up$lw); sh <- up$sh
  log_sh <- log(sh)
  n <- length(offset); p <- model$p; k <- model$k

  if (model$d == 0L) {
    acc <- numeric(p)
    for (j in seq_len(k)) {
      eta_j <- outer(offset, a[j, ], "+")
      l1p_j <- log1p(exp(.amd_v43_clip(sweep(eta_j, 2L, log_sh, "-"), -35.0, 35.0)))
      p0_j <- exp(-sweep(l1p_j, 2L, sh, "*"))
      acc <- acc + wk[[j]] * colMeans(p0_j)
    }
    return(acc)
  }

  gh <- .vi_gh_tensor_nodes(1L, order)
  z <- gh$t[, 1L]; wq <- exp(gh$lw)
  sd_b <- sqrt(rowSums(B * B))
  acc <- numeric(p)
  for (j in seq_len(k)) {
    p0_kj <- numeric(p)
    base_j <- outer(offset, a[j, ] - log_sh, "+")
    for (q in seq_along(z)) {
      del_q <- .amd_v43_clip(sweep(base_j, 2L, sd_b * z[[q]], "+"), -35.0, 35.0)
      p0_q <- exp(-sweep(log1p(exp(del_q)), 2L, sh, "*"))
      p0_kj <- p0_kj + wq[[q]] * colMeans(p0_q)
    }
    acc <- acc + wk[[j]] * p0_kj
  }
  acc
}

.vi_check_zeros_calibrated <- function(Y_test, offset_test, model, n_train) {
  n_test <- nrow(Y_test); p <- ncol(Y_test)
  obs_count <- colSums(Y_test == 0)
  obs_prob <- obs_count / as.double(n_test)
  pred_prob <- .vi_expected_zeros_nb(offset_test, model, order = 64L)

  k_comp <- max(as.double(model$k), 1.0)
  n_train_k <- max(as.double(n_train) / k_comp, 20.0)
  n_eff <- (as.double(n_test) * n_train_k) / (as.double(n_test) + n_train_k)
  eff_count <- obs_prob * n_eff
  alpha <- 0.002 / max(as.double(p), 1.0)

  lo <- ifelse(obs_count == 0, 0.0, stats::qbeta(alpha / 2.0, pmax(eff_count, 0.5), n_eff - eff_count + 1.0))
  hi <- ifelse(obs_count == n_test, 1.0, stats::qbeta(1.0 - alpha / 2.0, eff_count + 1.0, pmax(n_eff - eff_count, 0.5)))
  bad <- which((pred_prob < lo - 0.005) | (pred_prob > hi + 0.005))
  list(passed = (length(bad) == 0L), failed_columns = bad, observed_zero = obs_prob, predicted_zero = pred_prob)
}

# 1D and 2D Orthonormal Curved NB Unimodal Nulls -------------------------------

.vi_arc_nonfolding_psi_to_orth <- function(psi_4p, p) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  M <- matrix(psi_4p, nrow = 4L, ncol = p, byrow = TRUE)
  a <- M[1L, ]; b_raw <- M[2L, ]; u_raw <- M[3L, ]; d3 <- M[4L, ]
  nb2 <- sum(b_raw * b_raw) + 1e-6
  s <- sum(u_raw * b_raw) / nb2
  th_s <- tanh(s)
  gamma <- 0.70 + 1.00 * th_s
  c_raw <- u_raw + (gamma - s) * b_raw
  th <- rbind(a, b_raw + alpha1 * c_raw, sigma2 * c_raw, d3)
  list(th = as.double(t(th)), aux = list(b_raw = b_raw, u_raw = u_raw, nb2 = nb2, s = s, th_s = th_s, gamma = gamma))
}

.vi_arc_nonfolding_backprop <- function(g_orth_4p, p, aux) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  G <- matrix(g_orth_4p, nrow = 4L, ncol = p, byrow = TRUE)
  g0 <- G[1L, ]; g1 <- G[2L, ]; g2 <- G[3L, ]; g3 <- G[4L, ]
  g_c <- alpha1 * g1 + sigma2 * g2
  dgamma_ds <- 1.0 - aux$th_s * aux$th_s
  g_s <- sum(g_c * aux$b_raw) * (dgamma_ds - 1.0)
  g_u <- g_c + (g_s / aux$nb2) * aux$b_raw
  g_b <- g1 + (aux$gamma - aux$s) * g_c + (g_s / aux$nb2) * (aux$u_raw - 2.0 * aux$s * aux$b_raw)
  c(g0, g_b, g_u, g3)
}

.vi_cone1d_psi_to_orth <- function(psi_4p, p, kappa = 0.65) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  M <- matrix(psi_4p, nrow = 4L, ncol = p, byrow = TRUE)
  a <- M[1L, ]; b_raw <- M[2L, ]; u_raw <- M[3L, ]; v_raw <- M[4L, ]
  w <- c(u_raw, v_raw)
  nb <- sqrt(sum(b_raw * b_raw) + 1e-8)
  nw1 <- sqrt(1.0 + sum(w * w))
  cd <- (kappa * nb / nw1) * w
  c_raw <- cd[seq_len(p)]
  d3 <- cd[(p + 1L):(2L * p)]
  th <- rbind(a, b_raw + alpha1 * c_raw, sigma2 * c_raw, d3)
  list(th = as.double(t(th)), aux = list(b_raw = b_raw, w = w, cd = cd, nb = nb, nw1 = nw1))
}

.vi_cone1d_backprop <- function(g_orth_4p, p, aux, kappa = 0.65) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  G <- matrix(g_orth_4p, nrow = 4L, ncol = p, byrow = TRUE)
  g0 <- G[1L, ]; g1 <- G[2L, ]; g2 <- G[3L, ]; g3 <- G[4L, ]
  g_c_raw <- alpha1 * g1 + sigma2 * g2
  g_cd <- c(g_c_raw, g3)
  g_b_raw <- g1 + (sum(g_cd * aux$cd) / (aux$nb * aux$nb)) * aux$b_raw
  g_w <- (kappa * aux$nb / aux$nw1) * (g_cd - (sum(g_cd * aux$w) / (aux$nw1 * aux$nw1)) * aux$w)
  c(g0, g_b_raw, g_w)
}

.vi_cone2d_psi_to_orth <- function(psi_5p, p, kappa = 0.65) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  M <- matrix(psi_5p, nrow = 5L, ncol = p, byrow = TRUE)
  a <- M[1L, ]; b1 <- M[2L, ]; u1 <- M[3L, ]; b2 <- M[4L, ]; u2 <- M[5L, ]
  nb1 <- sqrt(sum(b1 * b1) + 1e-8); nu1 <- sqrt(1.0 + sum(u1 * u1))
  c1 <- (kappa * nb1 / nu1) * u1
  nb2 <- sqrt(sum(b2 * b2) + 1e-8); nu2 <- sqrt(1.0 + sum(u2 * u2))
  c2 <- (kappa * nb2 / nu2) * u2
  tm <- rbind(a, b1 + alpha1 * c1, sigma2 * c1, b2 + alpha1 * c2, sigma2 * c2)
  list(tm = as.double(t(tm)), aux = list(b1 = b1, u1 = u1, c1 = c1, nb1 = nb1, nu1 = nu1,
                                         b2 = b2, u2 = u2, c2 = c2, nb2 = nb2, nu2 = nu2))
}

.vi_cone2d_backprop <- function(g_orth_5p, p, aux, kappa = 0.65) {
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  G <- matrix(g_orth_5p, nrow = 5L, ncol = p, byrow = TRUE)
  g0 <- G[1L, ]; g1 <- G[2L, ]; g2 <- G[3L, ]; g3 <- G[4L, ]; g4 <- G[5L, ]
  gc1 <- alpha1 * g1 + sigma2 * g2
  gb1 <- g1 + (sum(gc1 * aux$c1) / (aux$nb1 * aux$nb1)) * aux$b1
  gu1 <- (kappa * aux$nb1 / aux$nu1) * (gc1 - (sum(gc1 * aux$u1) / (aux$nu1 * aux$nu1)) * aux$u1)
  gc2 <- alpha1 * g3 + sigma2 * g4
  gb2 <- g3 + (sum(gc2 * aux$c2) / (aux$nb2 * aux$nb2)) * aux$b2
  gu2 <- (kappa * aux$nb2 / aux$nu2) * (gc2 - (sum(gc2 * aux$u2) / (aux$nu2 * aux$nu2)) * aux$u2)
  c(g0, gb1, gu1, gb2, gu2)
}

.vi_curve_penalty <- function(theta, p, n) {
  th <- matrix(theta[seq_len(4L * p)], nrow = 4L, ncol = p, byrow = TRUE)
  c23 <- th[3:4, , drop = FALSE]
  val <- 0.5 * sum(c23 * c23) / (2.25 * n) + 0.5 * sum(th[2L, ]^2) / (9.0 * n)
  g_th <- matrix(0.0, nrow = 4L, ncol = p)
  g_th[2L, ] <- th[2L, ] / (9.0 * n)
  g_th[3:4, ] <- c23 / (2.25 * n)
  h <- theta[(4L * p + 1L):(5L * p)] - log(10.0)
  val <- val + 0.5 * sum(h * h) / (9.0 * n)
  list(val = val, grad = c(as.double(t(g_th)), h / (9.0 * n)))
}

.vi_eval_curved_nb <- function(theta, Y, offset, m, arc_prior, gradient = TRUE) {
  n <- nrow(Y); p <- ncol(Y)
  th <- matrix(theta[seq_len(4L * p)], nrow = 4L, ncol = p, byrow = TRUE)
  log_sh_v <- theta[(4L * p + 1L):(5L * p)]
  sh <- exp(log_sh_v)
  cg <- .vi_curve_grid(m)
  F_mat <- cg$F; G_mat <- cg$G; lw <- cg$lw

  eta_base <- F_mat %*% th  # (m x p)
  if (arc_prior) {
    h_mat <- G_mat %*% th
    vv <- exp(2.0 * .amd_v43_clip(eta_base, -25.0, 25.0)) * (h_mat * h_mat)
    sumvv <- pmax(rowSums(vv), 1e-200)
    logv <- 0.5 * log(sumvv)
    logZ <- .amd_v43_logsumexp(lw + logv)
    log_prior_vec <- lw + logv - logZ
    prior <- exp(log_prior_vec)
    w_arc <- vv / sumvv
    q_arc <- (exp(2.0 * .amd_v43_clip(eta_base, -25.0, 25.0)) * h_mat) / sumvv
  } else {
    logZ <- .amd_v43_logsumexp(lw)
    log_prior_vec <- lw - logZ
    prior <- exp(log_prior_vec)
  }

  sh_mat_n <- matrix(rep(sh, each = n), nrow = n, ncol = p)
  y_plus_sh_n <- Y + sh_mat_n
  const_sum <- rowSums(lgamma(y_plus_sh_n) - lgamma(sh_mat_n) - lgamma(Y + 1.0))
  if (gradient) {
    log_sh_n <- matrix(rep(log_sh_v, each = n), nrow = n, ncol = p)
    dig_diff <- digamma(y_plus_sh_n) - digamma(sh_mat_n) + log_sh_n + 1.0
  }

  if (!any(offset != 0.0)) {
    log_sh_m <- matrix(rep(log_sh_v, each = m), nrow = m, ncol = p)
    sh_mat_m <- matrix(rep(sh, each = m), nrow = m, ncol = p)
    del_m <- .amd_v43_clip(eta_base - log_sh_m, -35.0, 35.0)
    u_m <- exp(del_m)
    l1p_m <- log1p(u_m)
    den_m <- log_sh_m + l1p_m
    ll <- sweep(tcrossprod(Y, del_m - l1p_m), 2L, -as.double(l1p_m %*% sh) + log_prior_vec, "+")
    mx <- .vi_fast_row_max(ll)
    tot <- mx + log(rowSums(exp(ll - mx)))
    scores <- tot + const_sum
    if (!gradient) return(scores)
    W <- exp(ll - tot)
    avg <- colMeans(W)
    WY <- crossprod(W, Y) / as.double(n)
    WY_plus <- WY + outer(avg, sh)
    ratio_m <- u_m / (1.0 + u_m)
    residual <- WY - WY_plus * ratio_m
    g_th <- if (arc_prior) {
      delta_p <- avg - prior
      crossprod(F_mat, residual + w_arc * delta_p) + crossprod(G_mat, q_arc * delta_p)
    } else {
      crossprod(F_mat, residual)
    }
    gh <- sh * (colMeans(dig_diff) - colSums(den_m * avg) - colSums((WY_plus / sh_mat_m) / (1.0 + u_m)))
    return(list(val = mean(scores), grad = c(as.double(t(g_th)), gh)))
  }

  # Variable cell-offset column-wise (n x m) vectorized evaluation (zero per-row matrix allocations)
  d_base <- sweep(eta_base, 2L, log_sh_v, "-")  # (m x p)
  ll_acc <- matrix(0.0, nrow = n, ncol = m)
  for (j in seq_len(p)) {
    del_j <- .amd_v43_clip(outer(offset, d_base[, j], "+"), -35.0, 35.0)
    l1p_j <- log1p(exp(del_j))
    ll_acc <- ll_acc + Y[, j] * (del_j - l1p_j) - sh[[j]] * l1p_j
  }
  terms <- sweep(ll_acc, 2L, log_prior_vec, "+")
  mx <- .vi_fast_row_max(terms)
  tot <- mx + log(rowSums(exp(terms - mx)))
  scores <- tot + const_sum
  if (!gradient) return(scores)

  W <- exp(terms - tot)  # (n x m)
  avg <- colMeans(W)
  residual <- matrix(0.0, nrow = m, ncol = p)
  gh <- numeric(p)
  inv_n <- 1.0 / as.double(n)

  for (j in seq_len(p)) {
    del_j <- .amd_v43_clip(outer(offset, d_base[, j], "+"), -35.0, 35.0)
    u_j <- exp(del_j)
    l1p_j <- log1p(u_j)
    inv_1pu <- 1.0 / (1.0 + u_j)
    y_sh_j <- y_plus_sh_n[, j]
    de_j <- Y[, j] - y_sh_j * (1.0 - inv_1pu)
    residual[, j] <- colSums(W * de_j) * inv_n
    dh_j <- sh[[j]] * (dig_diff[, j] - (log_sh_v[[j]] + l1p_j) - (y_sh_j / sh[[j]]) * inv_1pu)
    gh[[j]] <- sum(W * dh_j) * inv_n
  }
  g_th <- if (arc_prior) {
    delta_p <- avg - prior
    crossprod(F_mat, residual + w_arc * delta_p) + crossprod(G_mat, q_arc * delta_p)
  } else {
    crossprod(F_mat, residual)
  }
  list(val = mean(scores), grad = c(as.double(t(g_th)), gh))
}

.vi_fit_curved_nb <- function(Y, offset, null_models, arc_prior = TRUE, n_starts = 3L, maxiter = 320L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Y); p <- ncol(Y)
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]; mu3 <- oc[["mu3"]]; sigma3 <- oc[["sigma3"]]

  m1 <- NULL; m2 <- NULL
  for (nm in null_models) {
    if (nm$d == 1L && is.null(m1)) m1 <- nm
    if (nm$d == 2L && is.null(m2)) m2 <- nm
  }
  if (is.null(m2)) m2 <- m1
  ref_m <- if (!is.null(m1)) m1 else null_models[[1L]]
  sh_init <- exp(ref_m$theta[(length(ref_m$theta) - p + 1L):length(ref_m$theta)])

  z_starts <- list()
  if (!is.null(m1)) {
    up1 <- .vi_unpack_nb(m1$theta, p, 1L, m1$d, m1$free_mask)
    z1 <- .vi_posterior_mode_nb(Y, offset, up1$a[1L, ], up1$B, up1$sh)$z
    z_starts[[length(z_starts) + 1L]] <- z1[, 1L]
  }
  if (!is.null(m2) && m2$d >= 2L) {
    up2 <- .vi_unpack_nb(m2$theta, p, 1L, m2$d, m2$free_mask)
    z2 <- .vi_posterior_mode_nb(Y, offset, up2$a[1L, ], up2$B, up2$sh)$z
    z_starts[[length(z_starts) + 1L]] <- z2[, 1L]
    z_starts[[length(z_starts) + 1L]] <- 0.70710678 * (z2[, 1L] + z2[, 2L])
    z_starts[[length(z_starts) + 1L]] <- 0.70710678 * (z2[, 1L] - z2[, 2L])
  }
  if (length(z_starts) == 0L) {
    L <- sweep(log(Y + 0.5), 1L, offset, "-")
    z_starts[[1L]] <- svd(sweep(L, 2L, colMeans(L), "-"), nu = 1L, nv = 0L)$u[, 1L]
  }

  if (arc_prior) {
    lo_b <- c(rep(-12.0, p), rep(-1.8, p), rep(-2.8, p), rep(-0.50, p), rep(log(.vi_shape_min), p))
    hi_b <- c(rep(10.0, p), rep(1.8, p), rep(2.8, p), rep(0.50, p), rep(log(.vi_shape_max), p))
  } else {
    lo_b <- c(rep(-12.0, p), rep(-1.8, p), rep(-3.5, p), rep(-2.5, p), rep(log(.vi_shape_min), p))
    hi_b <- c(rep(10.0, p), rep(1.8, p), rep(3.5, p), rep(2.5, p), rep(log(.vi_shape_max), p))
  }
  m_train <- 257L; m_fit <- 513L; m_chk <- 1025L

  best_fit <- NULL
  target <- sweep(log(Y + 0.5), 1L, offset, "-")

  for (s_idx in seq_len(min(as.integer(n_starts), length(z_starts)))) {
    z <- z_starts[[s_idx]]
    z <- .amd_v43_clip((z - mean(z)) / max(.amd_v43_np_std0(z), 0.01), -4.0, 4.0)
    F_emp <- cbind(1.0, z, (tanh(z) - alpha1 * z) / sigma2, (sqrt(1.0 + z * z) - mu3) / sigma3)
    th0 <- qr.coef(qr(F_emp), target)
    th0[is.na(th0)] <- 0.0
    th0[1L, ] <- .amd_v43_clip(th0[1L, ], -10.5, 8.5)
    th0[2L, ] <- .amd_v43_clip(th0[2L, ], -1.4, 1.4)
    th0[3L, ] <- .amd_v43_clip(th0[3L, ], -0.40, 0.40)
    th0[4L, ] <- .amd_v43_clip(th0[4L, ], -0.45, 0.45)
    if (sqrt(sum(th0[2L, ]^2)) < 0.02) th0[2L, 1L] <- 0.06

    if (arc_prior) {
      c0_raw <- th0[3L, ] / sigma2
      b0_raw <- .amd_v43_clip(th0[2L, ] - alpha1 * c0_raw, -1.4, 1.4)
      if (sqrt(sum(b0_raw^2)) < 0.05) b0_raw[[1L]] <- 0.10
      nb0_2 <- sum(b0_raw^2) + 1e-6
      raw_gam0 <- sum(c0_raw * b0_raw) / nb0_2
      gam0 <- .amd_v43_clip(raw_gam0, -0.15, 1.55)
      s0 <- atanh(.amd_v43_clip(gam0 - 0.70, -0.92, 0.92))
      c0_perp <- c0_raw - raw_gam0 * b0_raw
      u0_raw <- .amd_v43_clip(c0_perp + s0 * b0_raw, -2.5, 2.5)
      psi0 <- c(th0[1L, ], b0_raw, u0_raw, .amd_v43_clip(th0[4L, ], -0.45, 0.45), log(sh_init))

      make_arc_obj <- function(m_grid) {
        function(psi_vec) {
          mp <- .vi_arc_nonfolding_psi_to_orth(psi_vec[seq_len(4L * p)], p)
          th_full <- c(mp$th, psi_vec[(4L * p + 1L):(5L * p)])
          ev <- .vi_eval_curved_nb(th_full, Y, offset, m_grid, TRUE, TRUE)
          g_psi <- c(.vi_arc_nonfolding_backprop(ev$grad[seq_len(4L * p)], p, mp$aux), ev$grad[(4L * p + 1L):(5L * p)])
          pen <- .vi_curve_penalty(psi_vec, p, n)
          list(val = -ev$val + pen$val, grad = -g_psi + pen$grad)
        }
      }
      opt1 <- .vi_optim_lbfgsb(psi0, make_arc_obj(m_train), lo_b, hi_b, maxit = min(maxiter, 110L), ftol = 1e-9, pgtol = 1e-4)
      opt2 <- .vi_optim_lbfgsb(opt1$par, make_arc_obj(m_fit), lo_b, hi_b, maxit = max(120L, maxiter - 90L), ftol = 1e-10, pgtol = 6e-5)
      if (opt2$conv_code != 0L && maxiter >= 100L) {
        opt3 <- .vi_optim_lbfgsb(opt2$par, make_arc_obj(m_fit), lo_b, hi_b, maxit = 240L, ftol = 1e-9, pgtol = 1e-4)
        opt3$nit <- opt2$nit + opt3$nit
        opt2 <- opt3
      }
      mp_f <- .vi_arc_nonfolding_psi_to_orth(opt2$par[seq_len(4L * p)], p)
      th_final <- c(mp_f$th, opt2$par[(4L * p + 1L):(5L * p)])
      ev_chk <- .vi_eval_curved_nb(th_final, Y, offset, m_chk, TRUE, TRUE)
      g_chk <- c(.vi_arc_nonfolding_backprop(ev_chk$grad[seq_len(4L * p)], p, mp_f$aux), ev_chk$grad[(4L * p + 1L):(5L * p)])
    } else {
      c0_raw <- th0[3L, ] / sigma2
      b0_raw <- .amd_v43_clip(th0[2L, ] - alpha1 * c0_raw, -1.4, 1.4)
      if (sqrt(sum(b0_raw^2)) < 0.05) b0_raw[[1L]] <- 0.10
      nb0 <- sqrt(sum(b0_raw^2) + 1e-8)
      w0_dir <- c(c0_raw, th0[4L, ]) / max(0.65 * nb0, 1e-4)
      n_w0 <- sqrt(sum(w0_dir^2))
      if (n_w0 > 0.75) w0_dir <- w0_dir * (0.75 / n_w0)
      w0_init <- w0_dir / sqrt(max(1.0 - sum(w0_dir^2), 0.15))
      psi0 <- c(th0[1L, ], b0_raw, .amd_v43_clip(w0_init[seq_len(p)], -2.5, 2.5),
                .amd_v43_clip(w0_init[(p + 1L):(2L * p)], -1.8, 1.8), log(sh_init))

      make_cone_obj <- function(m_grid) {
        function(psi_vec) {
          mp <- .vi_cone1d_psi_to_orth(psi_vec[seq_len(4L * p)], p)
          th_full <- c(mp$th, psi_vec[(4L * p + 1L):(5L * p)])
          ev <- .vi_eval_curved_nb(th_full, Y, offset, m_grid, FALSE, TRUE)
          g_psi <- c(.vi_cone1d_backprop(ev$grad[seq_len(4L * p)], p, mp$aux), ev$grad[(4L * p + 1L):(5L * p)])
          pen <- .vi_curve_penalty(psi_vec, p, n)
          list(val = -ev$val + pen$val, grad = -g_psi + pen$grad)
        }
      }
      opt1 <- .vi_optim_lbfgsb(psi0, make_cone_obj(m_train), lo_b, hi_b, maxit = min(maxiter, 110L), ftol = 1e-9, pgtol = 1e-4)
      opt2 <- .vi_optim_lbfgsb(opt1$par, make_cone_obj(m_fit), lo_b, hi_b, maxit = max(120L, maxiter - 90L), ftol = 1e-10, pgtol = 6e-5)
      if (opt2$conv_code != 0L && maxiter >= 100L) {
        opt3 <- .vi_optim_lbfgsb(opt2$par, make_cone_obj(m_fit), lo_b, hi_b, maxit = 240L, ftol = 1e-9, pgtol = 1e-4)
        opt3$nit <- opt2$nit + opt3$nit
        opt2 <- opt3
      }
      mp_f <- .vi_cone1d_psi_to_orth(opt2$par[seq_len(4L * p)], p)
      th_final <- c(mp_f$th, opt2$par[(4L * p + 1L):(5L * p)])
      ev_chk <- .vi_eval_curved_nb(th_final, Y, offset, m_chk, FALSE, TRUE)
      g_chk <- c(.vi_cone1d_backprop(ev_chk$grad[seq_len(4L * p)], p, mp_f$aux), ev_chk$grad[(4L * p + 1L):(5L * p)])
    }

    pen_f <- .vi_curve_penalty(opt2$par, p, n)
    proj <- opt2$par - .amd_v43_clip(opt2$par + g_chk - pen_f$grad, lo_b, hi_b)
    pg_norm <- max(abs(proj))
    s_low <- .vi_eval_curved_nb(th_final, Y, offset, m_fit, arc_prior, FALSE)
    s_high <- .vi_eval_curved_nb(th_final, Y, offset, m_chk, arc_prior, FALSE)
    df <- abs(s_high - s_low)

    cand <- list(
      kind = if (arc_prior) "curved_arc_nb" else "curved_gauss_nb",
      arc_prior = arc_prior,
      theta = th_final, p = p, start = s_idx,
      parameters = length(psi0),
      train_loglik = sum(s_high),
      bic = -2.0 * sum(s_high) + length(psi0) * log(as.double(n)),
      converged = isTRUE(opt2$conv_code == 0L || pg_norm < 0.005),
      projected_gradient = pg_norm,
      precision_passed = isTRUE(max(df) < 0.025 && mean(df) < 0.0025),
      precision_max = max(df), precision_mean = mean(df),
      iterations = opt1$nit + opt2$nit
    )
    if (is.null(best_fit) ||
        (cand$converged && !best_fit$converged) ||
        (cand$converged == best_fit$converged && cand$train_loglik > best_fit$train_loglik)) {
      best_fit <- cand
    }
  }
  best_fit$seconds <- proc.time()[["elapsed"]] - t0
  best_fit
}

.vi_predict_curved_nb <- function(Y, offset, model) {
  th <- model$theta
  arc <- isTRUE(model$arc_prior)
  s_low <- .vi_eval_curved_nb(th, Y, offset, 513L, arc, FALSE)
  s_high <- .vi_eval_curved_nb(th, Y, offset, 1025L, arc, FALSE)
  for (m_next in c(2049L, 4097L)) {
    bad <- which(abs(s_high - s_low) > 0.005)
    if (length(bad) == 0L) break
    s_next <- .vi_eval_curved_nb(th, Y[bad, , drop = FALSE], offset[bad], m_next, arc, FALSE)
    s_low[bad] <- s_high[bad]
    s_high[bad] <- s_next
  }
  df <- abs(s_high - s_low)
  list(scores = s_high, check = list(passed = isTRUE(max(df) < 0.025 && mean(df) < 0.0025),
                                     maximum = max(df), mean = mean(df)))
}

.vi_posterior_mode_curved2d <- function(Y, offset, tm, shape, z_init = NULL) {
  n <- nrow(Y); p <- ncol(Y)
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  z <- if (is.null(z_init)) matrix(0.0, nrow = n, ncol = 2L) else .amd_v43_clip(z_init, -5.0, 5.0)

  eta_and_derivs <- function(zz) {
    z1 <- zz[, 1L]; z2 <- zz[, 2L]
    th1 <- tanh(z1); th2 <- tanh(z2)
    sech2_1 <- 1.0 - th1 * th1; sech2_2 <- 1.0 - th2 * th2
    f2_1 <- (th1 - alpha1 * z1) / sigma2
    f2_2 <- (th2 - alpha1 * z2) / sigma2
    df2_1 <- (sech2_1 - alpha1) / sigma2
    df2_2 <- (sech2_2 - alpha1) / sigma2
    d2f2_1 <- (-2.0 * th1 * sech2_1) / sigma2
    d2f2_2 <- (-2.0 * th2 * sech2_2) / sigma2
    eta <- outer(offset, tm[1L, ], "+") + outer(z1, tm[2L, ]) + outer(f2_1, tm[3L, ]) +
           outer(z2, tm[4L, ]) + outer(f2_2, tm[5L, ])
    J1 <- sweep(outer(df2_1, tm[3L, ]), 2L, tm[2L, ], "+")
    J2 <- sweep(outer(df2_2, tm[5L, ]), 2L, tm[4L, ], "+")
    K1 <- outer(d2f2_1, tm[3L, ])
    K2 <- outer(d2f2_2, tm[5L, ])
    list(eta = eta, J1 = J1, J2 = J2, K1 = K1, K2 = K2)
  }

  safe_hess <- function(h11_r, h12_r, h22_r) {
    tr <- h11_r + h22_r
    disc <- sqrt(pmax((h11_r - h22_r)^2 + 4.0 * (h12_r * h12_r), 0.0))
    lam_min <- 0.5 * (tr - disc)
    shf <- pmax(0.25 - lam_min, 0.0)
    list(h11 = h11_r + shf, h12 = h12_r, h22 = h22_r + shf)
  }

  for (it in seq_len(40L)) {
    ed <- eta_and_derivs(z)
    pt <- .vi_nb_point(Y, ed$eta, shape)
    g1 <- rowSums(pt$de * ed$J1) - z[, 1L]
    g2 <- rowSums(pt$de * ed$J2) - z[, 2L]
    if (max(max(abs(g1)), max(abs(g2))) < 1e-7) break
    sh_h <- safe_hess(
      1.0 + rowSums(pt$curv * ed$J1 * ed$J1 - pt$de * ed$K1),
      rowSums(pt$curv * ed$J1 * ed$J2),
      1.0 + rowSums(pt$curv * ed$J2 * ed$J2 - pt$de * ed$K2)
    )
    det <- pmax(sh_h$h11 * sh_h$h22 - sh_h$h12 * sh_h$h12, 1e-12)
    step <- .amd_v43_clip(cbind((sh_h$h22 * g1 - sh_h$h12 * g2) / det,
                                (-sh_h$h12 * g1 + sh_h$h11 * g2) / det), -3.0, 3.0)
    old_obj <- rowSums(pt$ll) - 0.5 * rowSums(z * z)
    scale <- rep(1.0, n)
    zz <- z
    for (ls in seq_len(14L)) {
      zz <- z + step * scale
      new_ll <- .vi_nb_point(Y, eta_and_derivs(zz)$eta, shape)$ll
      new_obj <- rowSums(new_ll) - 0.5 * rowSums(zz * zz)
      bad <- new_obj < (old_obj - 1e-10)
      if (!any(bad)) break
      scale[bad] <- scale[bad] * 0.5
    }
    z <- zz
    if (max(abs(step * scale)) < 1e-7) break
  }

  ed <- eta_and_derivs(z)
  pt <- .vi_nb_point(Y, ed$eta, shape)
  sh_h <- safe_hess(
    1.0 + rowSums(pt$curv * ed$J1 * ed$J1 - pt$de * ed$K1),
    rowSums(pt$curv * ed$J1 * ed$J2),
    1.0 + rowSums(pt$curv * ed$J2 * ed$J2 - pt$de * ed$K2)
  )
  det <- pmax(sh_h$h11 * sh_h$h22 - sh_h$h12 * sh_h$h12, 1e-12)
  sig11 <- sh_h$h22 / det; sig12 <- -sh_h$h12 / det; sig22 <- sh_h$h11 / det
  l11 <- sqrt(pmax(sig11, 1e-10))
  l21 <- sig12 / l11
  l22 <- sqrt(pmax(sig22 - l21 * l21, 1e-10))
  list(z = z, l11 = l11, l21 = l21, l22 = l22)
}

.vi_build_curved2d_cache <- function(Y, offset, theta, m, z_init = NULL) {
  n <- nrow(Y); p <- ncol(Y)
  tm <- matrix(theta[seq_len(5L * p)], nrow = 5L, ncol = p, byrow = TRUE)
  sh <- exp(theta[(5L * p + 1L):(6L * p)])
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]
  gh <- .vi_gh_tensor_nodes(2L, m)
  t_nodes <- gh$t; lw <- gh$lw; Q <- nrow(t_nodes)
  half_t2 <- 0.5 * rowSums(t_nodes * t_nodes)

  pm <- .vi_posterior_mode_curved2d(Y, offset, tm, sh, z_init = z_init)
  z0 <- pm$z
  logdet <- log(pm$l11) + log(pm$l22)

  Fq_list <- vector("list", Q)
  gamma <- matrix(0.0, nrow = n, ncol = Q)
  for (q in seq_len(Q)) {
    tq1 <- t_nodes[q, 1L]; tq2 <- t_nodes[q, 2L]
    z1 <- z0[, 1L] + pm$l11 * tq1
    z2 <- z0[, 2L] + pm$l21 * tq1 + pm$l22 * tq2
    gamma[, q] <- logdet + half_t2[[q]] - 0.5 * (z1 * z1 + z2 * z2) + lw[[q]]
    Fq_list[[q]] <- cbind(1.0, z1, (tanh(z1) - alpha1 * z1) / sigma2, z2, (tanh(z2) - alpha1 * z2) / sigma2)
  }
  list(Fq_list = Fq_list, gamma = gamma, z0 = z0)
}

.vi_eval_curved2d_cached <- function(theta, Y, offset, cache, gradient = TRUE) {
  n <- nrow(Y); p <- ncol(Y)
  tm <- matrix(theta[seq_len(5L * p)], nrow = 5L, ncol = p, byrow = TRUE)
  log_sh_v <- theta[(5L * p + 1L):(6L * p)]
  sh <- exp(log_sh_v)
  log_sh <- matrix(rep(log_sh_v, each = n), nrow = n, ncol = p)
  sh_mat <- matrix(rep(sh, each = n), nrow = n, ncol = p)
  y_plus_sh <- Y + sh_mat
  const_sum <- rowSums(lgamma(y_plus_sh) - lgamma(sh_mat) - lgamma(Y + 1.0))
  if (gradient) dig_diff <- digamma(y_plus_sh) - digamma(sh_mat) + log_sh + 1.0

  Fq_list <- cache$Fq_list; gam <- cache$gamma; Q <- ncol(gam)
  terms <- matrix(0.0, nrow = n, ncol = Q)
  u_list <- if (gradient) vector("list", Q) else NULL
  l1p_list <- if (gradient) vector("list", Q) else NULL

  for (q in seq_len(Q)) {
    eta_q <- (Fq_list[[q]] %*% tm) + offset
    del_q <- .amd_v43_clip(eta_q - log_sh, -35.0, 35.0)
    u_q <- exp(del_q)
    l1p_q <- log1p(u_q)
    terms[, q] <- const_sum + rowSums(-sh_mat * l1p_q + Y * (del_q - l1p_q)) + gam[, q]
    if (gradient) { u_list[[q]] <- u_q; l1p_list[[q]] <- l1p_q }
  }
  tot <- .vi_row_logsumexp(terms)
  if (!gradient) return(tot)

  w_mat <- exp(terms - tot)
  gtm_acc <- matrix(0.0, nrow = 5L, ncol = p)
  gh_acc <- numeric(p)
  for (q in seq_len(Q)) {
    wq <- w_mat[, q]
    inv_1pu <- 1.0 / (1.0 + u_list[[q]])
    de_q <- (Y - y_plus_sh * (1.0 - inv_1pu)) * wq
    gtm_acc <- gtm_acc + crossprod(Fq_list[[q]], de_q)
    den_q <- log_sh + l1p_list[[q]]
    dh_q <- sh_mat * (dig_diff - den_q - y_plus_sh * (inv_1pu / sh_mat))
    gh_acc <- gh_acc + colSums(dh_q * wq)
  }
  list(val = mean(tot), grad = c(as.double(t(gtm_acc / as.double(n))), gh_acc / as.double(n)))
}

.vi_eval_curved2d_global <- function(theta, Y, offset, m1d) {
  n <- nrow(Y); p <- ncol(Y)
  tm <- matrix(theta[seq_len(5L * p)], nrow = 5L, ncol = p, byrow = TRUE)
  log_sh_v <- theta[(5L * p + 1L):(6L * p)]
  sh <- exp(log_sh_v)
  cg2 <- .vi_curve2d_legendre_grid(m1d)
  F2 <- cg2$F2; lw2 <- cg2$lw2
  Q <- nrow(F2)

  eta_base <- F2 %*% tm  # (Q x p)
  sh_mat_n <- matrix(rep(sh, each = n), nrow = n, ncol = p)
  y_plus_sh_n <- Y + sh_mat_n
  const_sum <- rowSums(lgamma(y_plus_sh_n) - lgamma(sh_mat_n) - lgamma(Y + 1.0))
  d_base <- .amd_v43_clip(sweep(eta_base, 2L, log_sh_v, "-"), -35.0, 35.0)

  if (!any(offset != 0.0)) {
    l1p <- log1p(exp(d_base))
    ll <- sweep(tcrossprod(Y, d_base - l1p), 2L, -as.double(l1p %*% sh) + lw2, "+")
    mx <- .vi_fast_row_max(ll)
    return(mx + log(rowSums(exp(ll - mx))) + const_sum)
  }

  U_base <- exp(d_base)
  lin_base <- tcrossprod(Y, d_base)  # (n x Q) single BLAS DGEMM
  y_sum <- rowSums(Y)
  oc <- .amd_v43_clip(offset, -15.0, 15.0)
  exp_oc <- exp(oc)
  scores <- numeric(n)
  for (i in seq_len(n)) {
    L1p <- log1p(exp_oc[[i]] * U_base)
    pen_i <- as.double(L1p %*% y_plus_sh_n[i, ])
    terms_i <- oc[[i]] * y_sum[[i]] + lin_base[i, ] - pen_i + lw2
    mx_i <- max(terms_i)
    scores[[i]] <- mx_i + log(sum(exp(terms_i - mx_i))) + const_sum[[i]]
  }
  scores
}

.vi_fit_curved2d_nb <- function(Y, offset, null_models, maxiter_stage1 = 55L, maxiter_stage2 = 65L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Y); p <- ncol(Y)
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]

  m2 <- NULL
  for (nm in null_models) if (nm$d == 2L && is.null(m2)) m2 <- nm
  ref_m <- if (!is.null(m2)) m2 else null_models[[1L]]
  sh_init <- exp(ref_m$theta[(length(ref_m$theta) - p + 1L):length(ref_m$theta)])

  if (!is.null(m2) && m2$d == 2L) {
    up2 <- .vi_unpack_nb(m2$theta, p, 1L, 2L, m2$free_mask)
    z2 <- .vi_posterior_mode_nb(Y, offset, up2$a[1L, ], up2$B, up2$sh)$z
    z1_v <- z2[, 1L]; z2_v <- z2[, 2L]
  } else {
    L <- sweep(log(Y + 0.5), 1L, offset, "-")
    sv <- svd(sweep(L, 2L, colMeans(L), "-"), nu = 2L, nv = 0L)
    z1_v <- sv$u[, 1L]
    z2_v <- if (ncol(sv$u) >= 2L) sv$u[, 2L] else numeric(n)
  }

  z1_v <- .amd_v43_clip((z1_v - mean(z1_v)) / max(.amd_v43_np_std0(z1_v), 0.01), -4.0, 4.0)
  z2_v <- .amd_v43_clip((z2_v - mean(z2_v)) / max(.amd_v43_np_std0(z2_v), 0.01), -4.0, 4.0)
  F_emp <- cbind(1.0, z1_v, (tanh(z1_v) - alpha1 * z1_v) / sigma2, z2_v, (tanh(z2_v) - alpha1 * z2_v) / sigma2)
  th0 <- qr.coef(qr(F_emp), sweep(log(Y + 0.5), 1L, offset, "-"))
  th0[is.na(th0)] <- 0.0
  th0[1L, ] <- .amd_v43_clip(th0[1L, ], -10.5, 8.5)
  c1_0 <- th0[3L, ] / sigma2; c2_0 <- th0[5L, ] / sigma2
  b1_0 <- .amd_v43_clip(th0[2L, ] - alpha1 * c1_0, -1.4, 1.4)
  b2_0 <- .amd_v43_clip(th0[4L, ] - alpha1 * c2_0, -1.4, 1.4)
  if (sqrt(sum(b1_0^2)) < 0.05) b1_0[[1L]] <- 0.10
  if (sqrt(sum(b2_0^2)) < 0.05) b2_0[[min(2L, p)]] <- 0.10

  init_u_cone <- function(b_v, c_v) {
    nb_v <- sqrt(sum(b_v * b_v) + 1e-8)
    d_v <- c_v / max(0.65 * nb_v, 1e-4)
    nd <- sqrt(sum(d_v * d_v))
    if (nd > 0.75) d_v <- d_v * (0.75 / nd)
    .amd_v43_clip(d_v / sqrt(max(1.0 - sum(d_v * d_v), 0.15)), -2.5, 2.5)
  }
  psi0 <- c(th0[1L, ], b1_0, init_u_cone(b1_0, c1_0), b2_0, init_u_cone(b2_0, c2_0), log(sh_init))
  lo_b <- c(rep(-12.0, p), rep(-1.8, p), rep(-3.5, p), rep(-1.8, p), rep(-3.5, p), rep(log(.vi_shape_min), p))
  hi_b <- c(rep(10.0, p), rep(1.8, p), rep(3.5, p), rep(1.8, p), rep(3.5, p), rep(log(.vi_shape_max), p))

  pen2d <- function(ps) {
    tm <- matrix(ps[seq_len(5L * p)], nrow = 5L, ncol = p, byrow = TRUE)
    val <- 0.5 * sum(tm[c(3L, 5L), ]^2) / (4.0 * n) + 0.5 * sum(tm[c(2L, 4L), ]^2) / (9.0 * n)
    gt <- matrix(0.0, nrow = 5L, ncol = p)
    gt[c(2L, 4L), ] <- tm[c(2L, 4L), ] / (9.0 * n)
    gt[c(3L, 5L), ] <- tm[c(3L, 5L), ] / (4.0 * n)
    h <- ps[(5L * p + 1L):(6L * p)] - log(10.0)
    val <- val + 0.5 * sum(h * h) / (9.0 * n)
    list(val = val, grad = c(as.double(t(gt)), h / (9.0 * n)))
  }

  th_init <- c(.vi_cone2d_psi_to_orth(psi0[seq_len(5L * p)], p)$tm, psi0[(5L * p + 1L):(6L * p)])
  cache1 <- .vi_build_curved2d_cache(Y, offset, th_init, -5L, z_init = cbind(z1_v, z2_v))

  make_2d_obj <- function(cache_use) {
    function(ps) {
      mp <- .vi_cone2d_psi_to_orth(ps[seq_len(5L * p)], p)
      th_full <- c(mp$tm, ps[(5L * p + 1L):(6L * p)])
      ev <- .vi_eval_curved2d_cached(th_full, Y, offset, cache_use, TRUE)
      g_ps <- c(.vi_cone2d_backprop(ev$grad[seq_len(5L * p)], p, mp$aux), ev$grad[(5L * p + 1L):(6L * p)])
      pen <- pen2d(ps)
      list(val = -ev$val + pen$val, grad = -g_ps + pen$grad)
    }
  }

  opt1 <- .vi_optim_lbfgsb(psi0, make_2d_obj(cache1), lo_b, hi_b, maxit = maxiter_stage1, ftol = 1e-9, pgtol = 1.5e-4)
  th_mid <- c(.vi_cone2d_psi_to_orth(opt1$par[seq_len(5L * p)], p)$tm, opt1$par[(5L * p + 1L):(6L * p)])
  cache2 <- .vi_build_curved2d_cache(Y, offset, th_mid, -5L, z_init = cache1$z0)
  opt2 <- .vi_optim_lbfgsb(opt1$par, make_2d_obj(cache2), lo_b, hi_b, maxit = max(120L, maxiter_stage2), ftol = 1e-10, pgtol = 8e-5)
  nit_2d <- opt1$nit + opt2$nit
  if (opt2$conv_code != 0L && maxiter_stage2 >= 40L) {
    th_mid2 <- c(.vi_cone2d_psi_to_orth(opt2$par[seq_len(5L * p)], p)$tm, opt2$par[(5L * p + 1L):(6L * p)])
    cache2 <- .vi_build_curved2d_cache(Y, offset, th_mid2, -5L, z_init = cache2$z0)
    opt3 <- .vi_optim_lbfgsb(opt2$par, make_2d_obj(cache2), lo_b, hi_b, maxit = 220L, ftol = 1e-9, pgtol = 1e-4)
    nit_2d <- nit_2d + opt3$nit
    opt2 <- opt3
  }

  mp_h <- .vi_cone2d_psi_to_orth(opt2$par[seq_len(5L * p)], p)
  th_hat <- c(mp_h$tm, opt2$par[(5L * p + 1L):(6L * p)])
  ev_chk <- .vi_eval_curved2d_cached(th_hat, Y, offset, cache2, TRUE)
  g_chk <- c(.vi_cone2d_backprop(ev_chk$grad[seq_len(5L * p)], p, mp_h$aux), ev_chk$grad[(5L * p + 1L):(6L * p)])
  pen_c <- pen2d(opt2$par)
  proj <- opt2$par - .amd_v43_clip(opt2$par + g_chk - pen_c$grad, lo_b, hi_b)
  pg_norm <- max(abs(proj))
  s_low <- .vi_eval_curved2d_global(th_hat, Y, offset, 81L)

  list(
    kind = "curved2d_gauss_nb",
    theta = th_hat, p = p,
    parameters = length(psi0),
    train_loglik = sum(s_low),
    bic = -2.0 * sum(s_low) + length(psi0) * log(as.double(n)),
    converged = isTRUE(opt2$conv_code == 0L || pg_norm < 0.005),
    projected_gradient = pg_norm,
    precision_passed = TRUE,
    nodes_fit = 81L, nodes_check = 113L,
    iterations = nit_2d,
    seconds = proc.time()[["elapsed"]] - t0
  )
}

.vi_predict_curved2d_nb <- function(Y, offset, model) {
  th <- model$theta
  s_low <- .vi_eval_curved2d_global(th, Y, offset, 81L)
  s_high <- .vi_eval_curved2d_global(th, Y, offset, 113L)
  for (m_next in c(161L, 225L, 313L)) {
    diff_cur <- abs(s_high - s_low)
    if (max(diff_cur) < 0.018 && mean(diff_cur) < 0.0018) break
    thr <- if (mean(diff_cur) >= 0.0018) 0.0020 else 0.0090
    bad <- which(diff_cur > thr)
    if (length(bad) == 0L) break
    s_next <- .vi_eval_curved2d_global(th, Y[bad, , drop = FALSE], offset[bad], m_next)
    s_low[bad] <- s_high[bad]
    s_high[bad] <- s_next
  }
  df <- abs(s_high - s_low)
  list(scores = s_high, check = list(passed = isTRUE(max(df) < 0.025 && mean(df) < 0.0025),
                                     maximum = max(df), mean = mean(df)))
}

# Continuous Regime Models (Woodbury Student-t, Sinh-Arcsinh Skew-t, Curved-t) -

.vi_woodbury_mvt_logpdf <- function(Z, mu, B, psi, nu) {
  p <- ncol(Z); d <- ncol(B)
  inv_psi <- 1.0 / psi
  r <- sweep(Z, 2L, mu, "-")
  if (d == 0L) {
    logdet <- sum(log(psi))
    delta2 <- as.double((r * r) %*% inv_psi)
  } else {
    sqrt_inv_psi <- sqrt(inv_psi)
    A <- B * sqrt_inv_psi
    M <- diag(1.0, d) + crossprod(A)
    R_chol <- chol(M)  # upper triangular: R^T R = M
    logdet <- sum(log(psi)) + 2.0 * sum(log(diag(R_chol)))
    r_tilde <- sweep(r, 2L, sqrt_inv_psi, "*")
    proj <- r_tilde %*% A
    u <- backsolve(R_chol, t(proj), transpose = TRUE)
    delta2 <- pmax(rowSums(r_tilde * r_tilde) - colSums(u * u), 0.0)
  }
  const <- lgamma(0.5 * (nu + p)) - lgamma(0.5 * nu) - 0.5 * p * log(pi * nu) - 0.5 * logdet
  ll <- const - 0.5 * (nu + p) * log1p(delta2 / nu)
  list(ll = ll, delta2 = delta2)
}

.vi_fit_mvt_factor_mixture <- function(Z, k, d, fix_gaussian = FALSE, init_kind = "raw",
                                       seed_val = 101L, max_iter = 240L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Z); p <- ncol(Z)
  k <- as.integer(k)
  d_act <- as.integer(min(d, max(p - 1L, 0L)))

  labels <- if (k == 1L) {
    rep(1L, n)
  } else {
    Z_in <- if (identical(init_kind, "rank")) stats::qnorm(.vi_rank_cols_01(Z)) else .amd_v43_clip(Z, -5.0, 5.0)
    Z_km <- if (p > 12L) {
      sv <- svd(sweep(Z_in, 2L, colMeans(Z_in), "-"), nv = 0L)
      r_s <- min(k + 1L, ncol(sv$u))
      sweep(sv$u[, seq_len(r_s), drop = FALSE], 2L, sv$d[seq_len(r_s)], "*")
    } else Z_in
    .vi_kmeans_pp(Z_km, k, n_init = 6L, seed = as.integer(seed_val %% 2147483647))
  }

  mu <- matrix(0.0, nrow = k, ncol = p)
  pi_k <- numeric(k)
  z_mean <- colMeans(Z)
  for (j in seq_len(k)) {
    mj <- which(labels == j)
    cnt <- length(mj)
    pi_k[[j]] <- max(as.double(cnt), 2.0) / (as.double(n) + 2.0 * k)
    mu[j, ] <- if (cnt >= 3L) colMeans(Z[mj, , drop = FALSE]) else (z_mean + 0.1 * ((j - 1L) - 0.5 * k))
  }
  pi_k <- pi_k / sum(pi_k)

  res <- Z - mu[labels, , drop = FALSE]
  B <- if (d_act > 0L) {
    sv <- svd(res, nu = 0L)
    sweep(sv$v[, seq_len(d_act), drop = FALSE], 2L,
          pmin(sv$d[seq_len(d_act)] / sqrt(max(n - 1L, 1L)), 1.5), "*")
  } else matrix(0.0, nrow = p, ncol = 0L)

  psi <- pmax(colMeans(res * res) - (if (d_act > 0L) rowSums(B * B) else 0.0), 0.04)
  nu <- if (fix_gaussian) 200.0 else 8.0
  prev_ll <- -1e30
  converged <- FALSE
  it_used <- 0L
  psi_floor <- 0.025

  for (it in seq_len(max_iter)) {
    it_used <- it
    comp_ll <- matrix(0.0, nrow = n, ncol = k)
    comp_d2 <- matrix(0.0, nrow = n, ncol = k)
    for (j in seq_len(k)) {
      wb <- .vi_woodbury_mvt_logpdf(Z, mu[j, ], B, psi, nu)
      comp_ll[, j] <- wb$ll
      comp_d2[, j] <- wb$delta2
    }
    logs <- sweep(comp_ll, 2L, log(pmax(pi_k, 1e-12)), "+")
    tot <- .vi_row_logsumexp(logs)
    cur_ll <- sum(tot)
    if (it > 3L && abs(cur_ll - prev_ll) / max(n, 1L) < 1e-6) {
      converged <- TRUE
      break
    }
    prev_ll <- cur_ll

    resp <- exp(logs - tot)
    tau <- (nu + p) / (nu + comp_d2)
    w_eff <- resp * tau

    nk <- pmax(colSums(resp), 1e-8)
    pi_k <- pmax(nk / as.double(n), 1e-4)
    pi_k <- pi_k / sum(pi_k)
    wk_sum <- pmax(colSums(w_eff), 1e-8)
    for (j in seq_len(k)) {
      mu[j, ] <- as.double(crossprod(w_eff[, j], Z)) / wk_sum[[j]]
    }

    S_w <- matrix(0.0, nrow = p, ncol = p)
    for (j in seq_len(k)) {
      rj <- sweep(Z, 2L, mu[j, ], "-")
      S_w <- S_w + crossprod(rj * w_eff[, j], rj) / as.double(n)
    }
    diag(S_w) <- diag(S_w) + psi_floor / as.double(n)

    if (d_act == 0L) {
      psi <- pmax(diag(S_w), psi_floor)
    } else {
      for (fa_it in 1:2) {
        A <- B / psi
        M_inv <- solve(diag(1.0, d_act) + crossprod(B, A))
        beta_fa <- M_inv %*% t(A)
        S_beta <- S_w %*% t(beta_fa)
        Ezzt <- M_inv + beta_fa %*% S_beta
        B_new <- t(solve(t(Ezzt), t(S_beta)))
        psi <- pmax(diag(S_w) - rowSums(S_beta * B_new), psi_floor)
        B <- B_new
      }
    }

    if (!fix_gaussian && (it %% 2L == 0L)) {
      neg_ll_nu <- function(log_nu_shift) {
        nu_try <- 2.25 + exp(log_nu_shift)
        c_ll <- matrix(0.0, nrow = n, ncol = k)
        for (j in seq_len(k)) {
          c_ll[, j] <- .vi_woodbury_mvt_logpdf(Z, mu[j, ], B, psi, nu_try)$ll + log(max(pi_k[[j]], 1e-12))
        }
        -sum(.vi_row_logsumexp(c_ll))
      }
      opt_nu <- stats::optimize(neg_ll_nu, interval = c(-2.5, 5.3))
      nu <- 2.25 + exp(opt_nu$minimum)
    }
  }

  comp_ll <- matrix(0.0, nrow = n, ncol = k)
  for (j in seq_len(k)) {
    comp_ll[, j] <- .vi_woodbury_mvt_logpdf(Z, mu[j, ], B, psi, nu)$ll + log(max(pi_k[[j]], 1e-12))
  }
  tot <- .vi_row_logsumexp(comp_ll)
  train_ll <- sum(tot)
  n_b_free <- p * d_act - (d_act * (d_act - 1L)) %/% 2L
  n_params <- as.integer(k * p + n_b_free + p + max(k - 1L, 0L) + (if (fix_gaussian) 0L else 1L))
  list(
    kind = if (fix_gaussian) "mvn_factor" else "mvt_factor",
    k = k, d = d_act, p = p,
    mu = mu, B = B, psi = psi, pi = pi_k, nu = nu, init = init_kind,
    parameters = n_params,
    train_loglik = train_ll,
    bic = -2.0 * train_ll + n_params * log(as.double(n)),
    converged = isTRUE(converged),
    precision_passed = TRUE,
    iterations = it_used,
    seconds = proc.time()[["elapsed"]] - t0
  )
}

.vi_predict_mvt_factor_mixture <- function(Z, model) {
  n <- nrow(Z); k <- model$k
  comp_ll <- matrix(0.0, nrow = n, ncol = k)
  for (j in seq_len(k)) {
    comp_ll[, j] <- .vi_woodbury_mvt_logpdf(Z, model$mu[j, ], model$B, model$psi, model$nu)$ll +
                    log(max(model$pi[[j]], 1e-12))
  }
  tot <- .vi_row_logsumexp(comp_ll)
  list(scores = tot, resp = exp(comp_ll - tot))
}

.vi_sas_warp_and_logjac <- function(x, loc, scale, eps, delta) {
  z <- (x - loc) / scale
  arg <- delta * asinh(z) - eps
  w <- sinh(arg)
  log_jac <- log(delta) + log(cosh(arg)) - 0.5 * log1p(z * z) - log(scale)
  list(w = w, log_jac = log_jac)
}

.vi_fit_sas_marginal_warps <- function(Z) {
  n <- nrow(Z); p <- ncol(Z)
  warps <- vector("list", p)
  W <- matrix(0.0, nrow = n, ncol = p)
  jac_train <- numeric(n)
  all_conv <- TRUE

  for (j in seq_len(p)) {
    xj <- Z[, j]
    loc0 <- stats::median(xj)
    sc0 <- max(stats::median(abs(xj - loc0)) * 1.4826, .amd_v43_np_std0(xj) * 0.5, 1e-4)
    nll_1d <- function(params) {
      sc <- exp(params[[2L]]); delta <- exp(params[[4L]])
      sw <- .vi_sas_warp_and_logjac(xj, params[[1L]], sc, params[[3L]], delta)
      ll <- -0.5 * log(2.0 * pi) - 0.5 * (sw$w * sw$w) + sw$log_jac
      pen <- 0.5 * (params[[3L]]^2 + 4.0 * (params[[4L]]^2)) / as.double(n)
      -mean(ll) + pen
    }
    opt <- stats::optim(
      par = c(loc0, log(sc0), 0.0, 0.0), fn = nll_1d, method = "L-BFGS-B",
      lower = c(loc0 - 3.0 * sc0, log(sc0 * 0.2), -2.5, log(0.45)),
      upper = c(loc0 + 3.0 * sc0, log(sc0 * 5.0), 2.5, log(2.4)),
      control = list(maxit = 120L)
    )
    all_conv <- all_conv && isTRUE(opt$convergence == 0L)
    loc <- opt$par[[1L]]; sc <- exp(opt$par[[2L]]); eps <- opt$par[[3L]]; delta <- exp(opt$par[[4L]])
    sw <- .vi_sas_warp_and_logjac(xj, loc, sc, eps, delta)
    W[, j] <- sw$w
    jac_train <- jac_train + sw$log_jac
    warps[[j]] <- c(loc = loc, sc = sc, eps = eps, delta = delta)
  }
  list(W = W, jac_train = jac_train, warps = warps, converged = all_conv)
}

.vi_fit_skew_t_factor <- function(Z, d = 1L, precomputed_warps = NULL, max_iter = 240L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Z); p <- ncol(Z)
  pw <- if (is.null(precomputed_warps)) .vi_fit_sas_marginal_warps(Z) else precomputed_warps
  base <- .vi_fit_mvt_factor_mixture(pw$W, k = 1L, d = d, fix_gaussian = FALSE, seed_val = 303L, max_iter = max_iter)
  s_base <- .vi_predict_mvt_factor_mixture(pw$W, base)$scores
  tot <- s_base + pw$jac_train
  n_params <- as.integer(base$parameters + 4L * p)
  list(
    kind = "skew_t_factor",
    d = base$d, p = p,
    warps = pw$warps, base_model = base,
    parameters = n_params,
    train_loglik = sum(tot),
    bic = -2.0 * sum(tot) + n_params * log(as.double(n)),
    converged = isTRUE((is.null(pw$converged) || isTRUE(pw$converged)) && base$converged),
    precision_passed = TRUE,
    seconds = proc.time()[["elapsed"]] - t0
  )
}

.vi_predict_skew_t_factor <- function(Z, model) {
  n <- nrow(Z); p <- ncol(Z)
  W <- matrix(0.0, nrow = n, ncol = p)
  jac <- numeric(n)
  for (j in seq_len(p)) {
    wp <- model$warps[[j]]
    sw <- .vi_sas_warp_and_logjac(Z[, j], wp[["loc"]], wp[["sc"]], wp[["eps"]], wp[["delta"]])
    W[, j] <- sw$w
    jac <- jac + sw$log_jac
  }
  .vi_predict_mvt_factor_mixture(W, model$base_model)$scores + jac
}

.vi_eval_curved_t <- function(theta, Z, m, arc_prior, gradient = TRUE) {
  n <- nrow(Z); p <- ncol(Z)
  th <- matrix(theta[seq_len(4L * p)], nrow = 4L, ncol = p, byrow = TRUE)
  log_psi <- theta[(4L * p + 1L):(5L * p)]
  psi <- exp(log_psi)
  nu_shift <- theta[[5L * p + 1L]]
  nu <- 2.3 + exp(nu_shift)
  cg <- .vi_curve_grid(m)
  F_mat <- cg$F; G_mat <- cg$G; lw <- cg$lw

  mu_grid <- F_mat %*% th  # (m x p)
  if (arc_prior) {
    h_mat <- G_mat %*% th
    vv <- h_mat * h_mat
    sumvv <- pmax(rowSums(vv), 1e-200)
    logv <- 0.5 * log(sumvv)
    logZ <- .amd_v43_logsumexp(lw + logv)
    log_prior <- lw + logv - logZ
    prior <- exp(log_prior)
    q_arc <- h_mat / sumvv
  } else {
    logZ <- .amd_v43_logsumexp(lw)
    log_prior <- lw - logZ
    prior <- exp(log_prior)
  }

  const_1d <- lgamma(0.5 * (nu + 1.0)) - lgamma(0.5 * nu) - 0.5 * log(pi * nu)
  const_tot <- p * const_1d - 0.5 * sum(log_psi)
  dig_nu <- 0.5 * (digamma(0.5 * (nu + 1.0)) - digamma(0.5 * nu) - 1.0 / nu)

  inv_nu_psi <- 1.0 / (nu * psi)
  sum_l1p <- matrix(0.0, nrow = n, ncol = m)
  for (j in seq_len(p)) {
    df_j <- outer(Z[, j], mu_grid[, j], "-")
    sum_l1p <- sum_l1p + log1p((df_j * df_j) * inv_nu_psi[[j]])
  }
  terms <- sweep(const_tot - 0.5 * (nu + 1.0) * sum_l1p, 2L, log_prior, "+")
  mx <- .vi_fast_row_max(terms)
  scores <- mx + log(rowSums(exp(terms - mx)))
  if (!gradient) return(scores)

  W <- exp(terms - scores)
  avg <- colMeans(W)
  g_mu <- matrix(0.0, nrow = m, ncol = p)
  g_lpsi <- numeric(p)
  sum_u2_den <- matrix(0.0, nrow = n, ncol = m)
  inv_n <- 1.0 / as.double(n)

  for (j in seq_len(p)) {
    df_j <- outer(Z[, j], mu_grid[, j], "-")
    u2_j <- (df_j * df_j) * inv_nu_psi[[j]]
    denom_j <- 1.0 + u2_j
    u2_den_j <- u2_j / denom_j
    g_mu[, j] <- colSums(W * (df_j / denom_j)) * (((nu + 1.0) / (nu * psi[[j]])) * inv_n)
    g_lpsi[[j]] <- sum(W * (-0.5 + 0.5 * (nu + 1.0) * u2_den_j)) * inv_n
    sum_u2_den <- sum_u2_den + u2_den_j
  }
  g_nu_mean <- sum(W * (p * dig_nu - 0.5 * sum_l1p + 0.5 * ((nu + 1.0) / nu) * sum_u2_den)) * inv_n
  g_th <- if (arc_prior) {
    crossprod(F_mat, g_mu) + crossprod(G_mat, q_arc * (avg - prior))
  } else {
    crossprod(F_mat, g_mu)
  }
  grad <- c(as.double(t(g_th)), g_lpsi, g_nu_mean * (nu - 2.3))
  list(val = mean(scores), grad = grad)
}

.vi_fit_curved_t <- function(Z, arc_prior = TRUE, maxiter = 135L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Z); p <- ncol(Z)
  oc <- .vi_orthonormal_curve_constants()
  alpha1 <- oc[["alpha1"]]; sigma2 <- oc[["sigma2"]]; mu3 <- oc[["mu3"]]; sigma3 <- oc[["sigma3"]]
  sv <- svd(sweep(Z, 2L, colMeans(Z), "-"), nv = 0L)

  z_inits <- list(sv$u[, 1L])
  if (ncol(sv$u) >= 2L && arc_prior) {
    z_inits[[2L]] <- 0.70710678 * (sv$u[, 1L] + sv$u[, 2L])
  }

  if (arc_prior) {
    lo_b <- c(rep(-6.0, p), rep(-2.5, p), rep(-0.85, p), rep(-0.95, p), rep(log(0.02), p), -2.0)
    hi_b <- c(rep(6.0, p), rep(2.5, p), rep(0.85, p), rep(0.95, p), rep(log(10.0), p), 5.2)
  } else {
    lo_b <- c(rep(-6.0, p), rep(-2.5, p), rep(-3.5, p), rep(-2.5, p), rep(log(0.02), p), -2.0)
    hi_b <- c(rep(6.0, p), rep(2.5, p), rep(3.5, p), rep(2.5, p), rep(log(10.0), p), 5.2)
  }

  best <- NULL
  for (s_idx in seq_along(z_inits)) {
    z0 <- z_inits[[s_idx]]
    z <- .amd_v43_clip((z0 - mean(z0)) / max(.amd_v43_np_std0(z0), 0.01), -4.0, 4.0)
    F_emp <- cbind(1.0, z, (tanh(z) - alpha1 * z) / sigma2, (sqrt(1.0 + z * z) - mu3) / sigma3)
    th0 <- qr.coef(qr(F_emp), Z)
    th0[is.na(th0)] <- 0.0
    th0[2L, ] <- .amd_v43_clip(th0[2L, ], -1.8, 1.8)
    th0[3:4, ] <- .amd_v43_clip(th0[3:4, ], -0.6, 0.6)
    if (sqrt(sum(th0[2L, ]^2)) < 0.03) th0[2L, 1L] <- 0.08
    res <- Z - F_emp %*% th0
    psi_var0 <- .amd_v43_clip(colMeans(res * res), 0.04, 4.0)

    if (arc_prior) {
      psi0 <- c(as.double(t(th0)), log(psi_var0), log(8.0))
      make_arc_t <- function(m_grid) {
        function(th) {
          ev <- .vi_eval_curved_t(th, Z, m_grid, TRUE, TRUE)
          idx_nl <- (2L * p + 1L):(4L * p)
          c23 <- th[idx_nl]
          pen <- 0.5 * sum(c23 * c23) / (4.0 * n)
          gp <- numeric(length(th)); gp[idx_nl] <- c23 / (4.0 * n)
          list(val = -ev$val + pen, grad = -ev$grad + gp)
        }
      }
      opt1 <- .vi_optim_lbfgsb(psi0, make_arc_t(97L), lo_b, hi_b, maxit = min(maxiter, 110L), ftol = 1e-9, pgtol = 1e-4)
      opt2 <- .vi_optim_lbfgsb(opt1$par, make_arc_t(257L), lo_b, hi_b, maxit = max(45L, maxiter - 95L), ftol = 1e-10, pgtol = 5e-5)
      th_final <- opt2$par
      ev_g <- make_arc_t(257L)(opt2$par)
      proj_t <- opt2$par - .amd_v43_clip(opt2$par - ev_g$grad, lo_b, hi_b)
      pg_t <- max(abs(proj_t))
    } else {
      c0_r <- th0[3L, ] / sigma2
      b0_r <- .amd_v43_clip(th0[2L, ] - alpha1 * c0_r, -1.8, 1.8)
      if (sqrt(sum(b0_r^2)) < 0.05) b0_r[[1L]] <- 0.10
      nb0 <- sqrt(sum(b0_r^2) + 1e-8)
      w0_d <- c(c0_r, th0[4L, ]) / max(0.65 * nb0, 1e-4)
      nw0 <- sqrt(sum(w0_d^2))
      if (nw0 > 0.75) w0_d <- w0_d * (0.75 / nw0)
      w0_i <- w0_d / sqrt(max(1.0 - sum(w0_d^2), 0.15))
      psi0 <- c(th0[1L, ], b0_r, .amd_v43_clip(w0_i[seq_len(p)], -2.5, 2.5),
                .amd_v43_clip(w0_i[(p + 1L):(2L * p)], -1.8, 1.8), log(psi_var0), log(8.0))
      make_cone_t <- function(m_grid) {
        function(ps_vec) {
          mp <- .vi_cone1d_psi_to_orth(ps_vec[seq_len(4L * p)], p)
          th_full <- c(mp$th, ps_vec[(4L * p + 1L):length(ps_vec)])
          ev <- .vi_eval_curved_t(th_full, Z, m_grid, FALSE, TRUE)
          g_ps <- c(.vi_cone1d_backprop(ev$grad[seq_len(4L * p)], p, mp$aux), ev$grad[(4L * p + 1L):length(ps_vec)])
          idx_nl <- (2L * p + 1L):(4L * p)
          c23 <- ps_vec[idx_nl]
          pen <- 0.5 * sum(c23 * c23) / (6.0 * n)
          gp <- numeric(length(ps_vec)); gp[idx_nl] <- c23 / (6.0 * n)
          list(val = -ev$val + pen, grad = -g_ps + gp)
        }
      }
      opt1 <- .vi_optim_lbfgsb(psi0, make_cone_t(97L), lo_b, hi_b, maxit = min(maxiter, 110L), ftol = 1e-9, pgtol = 1e-4)
      opt2 <- .vi_optim_lbfgsb(opt1$par, make_cone_t(257L), lo_b, hi_b, maxit = max(45L, maxiter - 95L), ftol = 1e-10, pgtol = 5e-5)
      th_final <- c(.vi_cone1d_psi_to_orth(opt2$par[seq_len(4L * p)], p)$th, opt2$par[(4L * p + 1L):length(opt2$par)])
      ev_g <- make_cone_t(257L)(opt2$par)
      proj_t <- opt2$par - .amd_v43_clip(opt2$par - ev_g$grad, lo_b, hi_b)
      pg_t <- max(abs(proj_t))
    }

    s_low <- .vi_eval_curved_t(th_final, Z, 513L, arc_prior, FALSE)
    s_high <- .vi_eval_curved_t(th_final, Z, 1025L, arc_prior, FALSE)
    df <- abs(s_high - s_low)
    cand <- list(
      kind = if (arc_prior) "cont_curved_arc_t" else "cont_curved_gauss_t",
      arc_prior = arc_prior, theta = th_final, p = p,
      parameters = length(psi0),
      train_loglik = sum(s_high),
      bic = -2.0 * sum(s_high) + length(psi0) * log(as.double(n)),
      converged = isTRUE(opt2$conv_code == 0L || pg_t < 0.005),
      projected_gradient = pg_t,
      precision_passed = isTRUE(max(df) < 0.03 && mean(df) < 0.003),
      precision_max = max(df),
      iterations = opt1$nit + opt2$nit
    )
    if (is.null(best) ||
        (cand$converged && !best$converged) ||
        (cand$converged == best$converged && cand$train_loglik > best$train_loglik)) {
      best <- cand
    }
  }
  best$seconds <- proc.time()[["elapsed"]] - t0
  best
}

.vi_predict_curved_t <- function(Z, model) {
  arc <- isTRUE(model$arc_prior)
  s_low <- .vi_eval_curved_t(model$theta, Z, 513L, arc, FALSE)
  s_high <- .vi_eval_curved_t(model$theta, Z, 1025L, arc, FALSE)
  df <- abs(s_high - s_low)
  list(scores = s_high, check = list(passed = isTRUE(max(df) < 0.03 && mean(df) < 0.003),
                                     maximum = max(df), mean = mean(df)))
}

# Stage 2 & Stage 3: Strictly Non-Circular D -> V -> E Verifier ----------------

.vi_v_parsimony_score <- function(ev) {
  vr <- as.double(if (is.null(ev$V_ranking)) -1e9 else ev$V_ranking)
  if (vr <= 0.0) return(vr)
  vr / (max(as.double(length(ev$columns)), 4.0)^0.35)
}

.vi_paired_contrast <- function(scores_mix, scores_null, alpha_one_sided = 0.05, block_vec = NULL) {
  df <- as.double(scores_mix) - as.double(scores_null)
  if (is.null(block_vec)) {
    n <- length(df)
    mn <- mean(df)
    sd_v <- if (n > 1L) stats::sd(df) else 0.0
    se <- sd_v / sqrt(max(as.double(n), 1.0))
    crit <- stats::qt(1.0 - alpha_one_sided, df = max(n - 1L, 1L))
    lower <- mn - crit * se
    return(list(mean = mn, se = se, lower = lower, alpha = alpha_one_sided, passed = isTRUE(lower > 0.0)))
  }
  # Block-aware contrast: rows of the same block are not independent replicates,
  # so the paired differences are averaged within each block and the t interval
  # uses the number of blocks (degrees of freedom = blocks - 1).
  b <- as.character(block_vec)
  ub <- unique(b)
  df_blk <- vapply(ub, function(bk) mean(df[b == bk]), numeric(1L))
  n_u <- length(df_blk)
  mn <- mean(df_blk)
  sd_v <- if (n_u > 1L) stats::sd(df_blk) else 0.0
  se <- sd_v / sqrt(max(as.double(n_u), 1.0))
  crit <- stats::qt(1.0 - alpha_one_sided, df = max(n_u - 1L, 1L))
  lower <- mn - crit * se
  row_se <- if (length(df) > 1L) stats::sd(df) / sqrt(as.double(length(df))) else 0.0
  row_lower <- mean(df) - stats::qt(1.0 - alpha_one_sided, df = max(length(df) - 1L, 1L)) * row_se
  list(mean = mn, se = se, lower = lower, alpha = alpha_one_sided, passed = isTRUE(lower > 0.0),
       n_units = n_u, df = max(n_u - 1L, 1L), row_mean = mean(df), row_lower_ignoring_blocks = row_lower,
       block_scores = df_blk)
}

.vi_pick_min_bic <- function(cands) {
  ord <- order(
    vapply(cands, `[[`, numeric(1L), "bic"),
    vapply(cands, `[[`, integer(1L), "parameters"),
    vapply(cands, `[[`, character(1L), "name")
  )
  cands[[ord[[1L]]]]
}

.vi_evaluate_count_support <- function(case_id, tag, columns, counts_all, offset_all,
                                       idx_D, idx_V, include_tier2 = FALSE, seed_offset = 0L,
                                       row_compatible = NULL, block_V = NULL) {
  columns <- as.integer(columns)
  comp_ok <- attr(offset_all, "comp_compatible")
  if ((!is.null(row_compatible) && any(!row_compatible[idx_V])) ||
      (!is.null(comp_ok) && any(!comp_ok[idx_V]))) {
    return(list(tag = tag, columns = columns, status = "V_INCOMPATIBLE_WITH_D_COUNT_REGIME",
                V_tier1_eligible = FALSE, V_eligible = FALSE, V_ranking = -1e9, V_numerical = FALSE))
  }
  if (!is.null(attr(offset_all, "valid")) && !isTRUE(attr(offset_all, "valid"))) {
    return(list(tag = tag, columns = columns, status = "ABSTAIN_INSUFFICIENT_COMPLEMENT_EXPOSURE",
                V_tier1_eligible = FALSE, V_eligible = FALSE, V_ranking = -1e9, V_numerical = TRUE))
  }
  Y_D <- counts_all[idx_D, columns, drop = FALSE]
  Y_V <- counts_all[idx_V, columns, drop = FALSE]
  off_D <- offset_all[idx_D]; off_V <- offset_all[idx_V]
  n_D <- nrow(Y_D); p <- ncol(Y_D); n_V <- nrow(Y_V)

  min_D_cluster <- max(20L, as.integer(floor(0.045 * n_D)))
  mix_candidates <- list()
  any_unconv_mix <- FALSE
  k_grid <- if (p >= 12L) 2:4 else 2:3

  for (k in k_grid) {
    mkey <- sprintf("mix_k%d_d0_raw", k)
    m <- .vi_fit_nb_factor(Y_D, off_D, k = k, d = 0L, init_kind = "raw",
                           seed_val = .vi_deterministic_seed(paste(case_id, tag, mkey, sep = ":"), seed_offset))
    if (!(m$converged && m$precision_passed)) {
      any_unconv_mix <- TRUE
      next
    }
    lw_D <- .vi_unpack_nb(m$theta, p, k, 0L, m$free_mask)$lw
    if (min(exp(lw_D)) < 0.045) next
    resp_D <- .vi_predict_nb_factor(Y_D, off_D, m)$resp
    counts_D <- tabulate(max.col(resp_D, ties.method = "first"), nbins = k)
    if (min(counts_D) < min_D_cluster) next
    m$name <- mkey
    mix_candidates[[length(mix_candidates) + 1L]] <- m
  }

  if (p >= 4L) {
    k_best_d0 <- if (length(mix_candidates) > 0L) .vi_pick_min_bic(mix_candidates)$k else 2L
    mkey <- sprintf("mix_k%d_d1_raw", k_best_d0)
    sd_d1 <- .vi_deterministic_seed(paste(case_id, tag, mkey, sep = ":"), seed_offset)
    m <- .vi_fit_nb_factor(Y_D, off_D, k = k_best_d0, d = 1L, init_kind = "raw",
                           seed_val = sd_d1,
                           maxiter_stage1 = 60L, maxiter_stage2 = 70L)
    if (m$converged && m$precision_passed) {
      lw_D <- .vi_unpack_nb(m$theta, p, k_best_d0, 1L, m$free_mask)$lw
      if (min(exp(lw_D)) >= 0.045) {
        resp_D <- .vi_predict_nb_factor(Y_D, off_D, m)$resp
        counts_D <- tabulate(max.col(resp_D, ties.method = "first"), nbins = k_best_d0)
        if (min(counts_D) >= min_D_cluster) {
          m$name <- mkey
          mix_candidates[[length(mix_candidates) + 1L]] <- m
        }
      }
    } else {
      any_unconv_mix <- TRUE
    }
  }

  if (length(mix_candidates) == 0L) {
    st_no_mix <- if (any_unconv_mix) "UNCONVERGED_D_MIXTURE" else "NO_SUPPORTED_D_MIXTURE"
    return(list(tag = tag, columns = columns, status = st_no_mix,
                V_tier1_eligible = FALSE, V_eligible = FALSE, V_ranking = -1e9,
                V_numerical = !any_unconv_mix))
  }

  chosen_mix <- .vi_pick_min_bic(mix_candidates)
  pr_V <- .vi_predict_nb_factor(Y_V, off_V, chosen_mix)
  mix_V_scores <- pr_V$scores
  k_sel <- chosen_mix$k
  lw_sel <- .vi_unpack_nb(chosen_mix$theta, p, k_sel, chosen_mix$d, chosen_mix$free_mask)$lw
  v_counts <- tabulate(max.col(pr_V$resp, ties.method = "first"), nbins = k_sel)
  min_V_cluster <- max(6L, as.integer(floor(0.035 * n_V)))
  v_support <- isTRUE(min(exp(lw_sel)) >= 0.045 && min(v_counts) >= min_V_cluster)
  v_zero <- .vi_check_zeros_calibrated(Y_V, off_V, chosen_mix, n_train = n_D)
  v_numerical <- isTRUE(chosen_mix$converged && chosen_mix$precision_passed && pr_V$check$passed)

  if (!(v_support && v_zero$passed && v_numerical)) {
    return(list(
      tag = tag, columns = columns, status = "EVALUATED_SHORT_CIRCUIT_SUPPORT_OR_ZERO",
      chosen_mix = chosen_mix, null_models = list(),
      V_tier1_eligible = FALSE, V_eligible = FALSE, V_numerical = v_numerical && !any_unconv_mix,
      V_support = v_support, V_cluster_counts = v_counts, V_zero = v_zero,
      V_contrasts = list(), V_ranking = -1e8
    ))
  }

  null_models <- list(); null_V_scores <- list(); v_contrasts <- list(); factor_null_list <- list()
  d_tier1_max <- min(2L, max(p - 1L, 0L))

  for (d_val in 0:d_tier1_max) {
    key <- paste0("null_d", d_val)
    mn <- .vi_fit_nb_factor(Y_D, off_D, k = 1L, d = d_val, init_kind = "raw",
                            seed_val = .vi_deterministic_seed(paste(case_id, tag, key, sep = ":"), seed_offset),
                            maxiter_stage1 = 100L, maxiter_stage2 = 120L)
    pr_n <- .vi_predict_nb_factor(Y_V, off_V, mn)
    null_models[[key]] <- mn
    null_V_scores[[key]] <- pr_n$scores
    factor_null_list[[length(factor_null_list) + 1L]] <- mn
    v_numerical <- v_numerical && isTRUE(mn$converged && mn$precision_passed && pr_n$check$passed)
    c_res <- .vi_paired_contrast(mix_V_scores, pr_n$scores, 0.05, block_vec = block_V)
    v_contrasts[[key]] <- c_res
    if (!c_res$passed) {
      return(list(
        tag = tag, columns = columns, status = paste0("REJECTED_BY_", toupper(key)),
        chosen_mix = chosen_mix, null_models = null_models, factor_null_list = factor_null_list,
        mix_V_scores = mix_V_scores, V_tier1_eligible = FALSE, V_eligible = FALSE,
        V_numerical = v_numerical && !any_unconv_mix, V_support = v_support, V_cluster_counts = v_counts,
        V_zero = v_zero, V_contrasts = v_contrasts, V_ranking = c_res$lower
      ))
    }
  }

  lowers <- vapply(v_contrasts, `[[`, numeric(1L), "lower")
  ev_rec <- list(
    tag = tag, columns = columns, status = "TIER1_PASSED",
    chosen_mix = chosen_mix, null_models = null_models, null_V_scores = null_V_scores,
    factor_null_list = factor_null_list, mix_V_scores = mix_V_scores,
    V_tier1_eligible = isTRUE(v_numerical && v_support && v_zero$passed),
    V_eligible = FALSE, V_numerical = v_numerical, V_support = v_support,
    V_cluster_counts = v_counts, V_zero = v_zero, V_contrasts = v_contrasts,
    V_ranking = min(lowers)
  )
  if (include_tier2) {
    return(.vi_upgrade_count_tier2(case_id, ev_rec, counts_all, offset_all, idx_D, idx_V, seed_offset = seed_offset, block_V = block_V))
  }
  ev_rec
}

.vi_upgrade_count_tier2 <- function(case_id, ev_rec, counts_all, offset_all, idx_D, idx_V, seed_offset = 0L,
                                    block_V = NULL) {
  if (!isTRUE(ev_rec$V_tier1_eligible)) return(ev_rec)
  columns <- ev_rec$columns; tag <- ev_rec$tag
  Y_D <- counts_all[idx_D, columns, drop = FALSE]
  Y_V <- counts_all[idx_V, columns, drop = FALSE]
  off_D <- offset_all[idx_D]; off_V <- offset_all[idx_V]
  p <- ncol(Y_D)

  null_models <- ev_rec$null_models
  null_V_scores <- ev_rec$null_V_scores
  v_contrasts <- ev_rec$V_contrasts
  factor_null_list <- ev_rec$factor_null_list
  mix_V_scores <- ev_rec$mix_V_scores
  v_numerical <- isTRUE(ev_rec$V_numerical)

  if (p >= 4L) {
    key <- "null_d3"
    m3 <- .vi_fit_nb_factor(Y_D, off_D, k = 1L, d = 3L, init_kind = "raw",
                            seed_val = .vi_deterministic_seed(paste(case_id, tag, key, sep = ":"), seed_offset),
                            maxiter_stage1 = 90L, maxiter_stage2 = 110L)
    pr3 <- .vi_predict_nb_factor(Y_V, off_V, m3)
    null_models[[key]] <- m3; null_V_scores[[key]] <- pr3$scores
    factor_null_list[[length(factor_null_list) + 1L]] <- m3
    v_numerical <- v_numerical && isTRUE(m3$converged && m3$precision_passed && pr3$check$passed)
    c3 <- .vi_paired_contrast(mix_V_scores, pr3$scores, 0.05, block_vec = block_V)
    v_contrasts[[key]] <- c3
    if (!c3$passed) {
      ev_rec$status <- "REJECTED_BY_NULL_D3"
      ev_rec$null_models <- null_models; ev_rec$V_eligible <- FALSE
      ev_rec$V_numerical <- v_numerical; ev_rec$V_contrasts <- v_contrasts
      ev_rec$V_ranking <- c3$lower
      return(ev_rec)
    }
  }

  for (item in list(list(arc = FALSE, nm = "curved_gauss"), list(arc = TRUE, nm = "curved_arc"))) {
    mc <- .vi_fit_curved_nb(Y_D, off_D, factor_null_list, arc_prior = item$arc, n_starts = 2L, maxiter = 200L)
    prc <- .vi_predict_curved_nb(Y_V, off_V, mc)
    null_models[[item$nm]] <- mc; null_V_scores[[item$nm]] <- prc$scores
    v_numerical <- v_numerical && isTRUE(mc$converged && mc$precision_passed && prc$check$passed)
    c_res <- .vi_paired_contrast(mix_V_scores, prc$scores, 0.05, block_vec = block_V)
    v_contrasts[[item$nm]] <- c_res
    if (!c_res$passed) {
      ev_rec$status <- paste0("REJECTED_BY_", toupper(item$nm))
      ev_rec$null_models <- null_models; ev_rec$V_eligible <- FALSE
      ev_rec$V_numerical <- v_numerical; ev_rec$V_contrasts <- v_contrasts
      ev_rec$V_ranking <- c_res$lower
      return(ev_rec)
    }
  }

  if (p >= 4L) {
    mc2 <- .vi_fit_curved2d_nb(Y_D, off_D, factor_null_list)
    prc2 <- .vi_predict_curved2d_nb(Y_V, off_V, mc2)
    null_models[["curved2d_gauss"]] <- mc2; null_V_scores[["curved2d_gauss"]] <- prc2$scores
    v_numerical <- v_numerical && isTRUE(mc2$converged && mc2$precision_passed && prc2$check$passed)
    c_res2 <- .vi_paired_contrast(mix_V_scores, prc2$scores, 0.05, block_vec = block_V)
    v_contrasts[["curved2d_gauss"]] <- c_res2
    if (!c_res2$passed) {
      ev_rec$status <- "REJECTED_BY_CURVED2D_GAUSS"
      ev_rec$null_models <- null_models; ev_rec$V_eligible <- FALSE
      ev_rec$V_numerical <- v_numerical; ev_rec$V_contrasts <- v_contrasts
      ev_rec$V_ranking <- c_res2$lower
      return(ev_rec)
    }
  }

  lowers <- vapply(v_contrasts, `[[`, numeric(1L), "lower")
  all_passed <- all(vapply(v_contrasts, `[[`, logical(1L), "passed"))
  ev_rec$status <- "EVALUATED_FULL_ENVELOPE"
  ev_rec$null_models <- null_models
  ev_rec$null_V_scores <- null_V_scores
  ev_rec$V_eligible <- isTRUE(v_numerical && ev_rec$V_support && ev_rec$V_zero$passed && all_passed)
  ev_rec$V_numerical <- v_numerical
  ev_rec$V_contrasts <- v_contrasts
  ev_rec$V_ranking <- min(lowers)
  ev_rec
}

.vi_evaluate_continuous_support <- function(case_id, tag, columns, X_all, idx_D, idx_V,
                                            include_tier2 = FALSE, seed_offset = 0L,
                                            max_iter_mvt = 240L, block_V = NULL) {
  columns <- as.integer(columns)
  X_D_raw <- X_all[idx_D, columns, drop = FALSE]
  X_V_raw <- X_all[idx_V, columns, drop = FALSE]
  mu_D <- colMeans(X_D_raw)
  sd_D <- pmax(apply(X_D_raw, 2L, stats::sd), 1e-8)
  Z_D <- sweep(sweep(X_D_raw, 2L, mu_D, "-"), 2L, sd_D, "/")
  Z_V <- sweep(sweep(X_V_raw, 2L, mu_D, "-"), 2L, sd_D, "/")
  n_D <- nrow(Z_D); p <- ncol(Z_D); n_V <- nrow(Z_V)

  min_D_cluster <- max(20L, as.integer(floor(0.045 * n_D)))
  mix_candidates <- list()
  any_unconv_mix <- FALSE
  k_grid <- if (p >= 10L) 2:4 else 2:3

  fit_mvt_with_retry <- function(k_use, d_use, init_use, sd_use) {
    m1 <- .vi_fit_mvt_factor_mixture(Z_D, k = k_use, d = d_use, fix_gaussian = FALSE,
                                     init_kind = init_use, seed_val = sd_use, max_iter = max_iter_mvt)
    if (!isTRUE(m1$converged) && max_iter_mvt >= 85L) {
      m1 <- .vi_fit_mvt_factor_mixture(Z_D, k = k_use, d = d_use, fix_gaussian = FALSE,
                                       init_kind = init_use, seed_val = sd_use, max_iter = 2L * max_iter_mvt)
    }
    m1
  }

  for (k in k_grid) {
    for (init_kind in c("raw", "rank")) {
      mkey <- sprintf("mvt_mix_k%d_d0_%s", k, init_kind)
      m <- fit_mvt_with_retry(k, 0L, init_kind,
                              .vi_deterministic_seed(paste(case_id, tag, mkey, sep = ":"), seed_offset))
      if (!isTRUE(m$converged && m$precision_passed)) {
        any_unconv_mix <- TRUE
        next
      }
      if (min(m$pi) < 0.045) next
      resp_D <- .vi_predict_mvt_factor_mixture(Z_D, m)$resp
      counts_D <- tabulate(max.col(resp_D, ties.method = "first"), nbins = k)
      if (min(counts_D) < min_D_cluster) next
      m$name <- mkey
      mix_candidates[[length(mix_candidates) + 1L]] <- m
    }
  }

  if (p >= 4L) {
    k_for_d1 <- if (length(mix_candidates) > 0L) sort(unique(c(2L, .vi_pick_min_bic(mix_candidates)$k))) else c(2L, 3L)
    for (k in k_for_d1) {
      if (!(k %in% k_grid)) next
      mkey <- sprintf("mvt_mix_k%d_d1_raw", k)
      m <- fit_mvt_with_retry(k, 1L, "raw",
                              .vi_deterministic_seed(paste(case_id, tag, mkey, sep = ":"), seed_offset))
      if (!isTRUE(m$converged && m$precision_passed)) {
        any_unconv_mix <- TRUE
        next
      }
      if (min(m$pi) < 0.045) next
      resp_D <- .vi_predict_mvt_factor_mixture(Z_D, m)$resp
      counts_D <- tabulate(max.col(resp_D, ties.method = "first"), nbins = k)
      if (min(counts_D) < min_D_cluster) next
      m$name <- mkey
      mix_candidates[[length(mix_candidates) + 1L]] <- m
    }
  }

  if (length(mix_candidates) == 0L) {
    st_no_mix <- if (any_unconv_mix) "UNCONVERGED_D_MIXTURE" else "NO_SUPPORTED_D_MIXTURE"
    return(list(tag = tag, columns = columns, status = st_no_mix,
                V_tier1_eligible = FALSE, V_eligible = FALSE, V_ranking = -1e9,
                V_numerical = !any_unconv_mix))
  }

  chosen_mix <- .vi_pick_min_bic(mix_candidates)
  v_numerical <- isTRUE(chosen_mix$converged && chosen_mix$precision_passed)
  pr_V <- .vi_predict_mvt_factor_mixture(Z_V, chosen_mix)
  mix_V_scores <- pr_V$scores
  k_sel <- chosen_mix$k
  v_counts <- tabulate(max.col(pr_V$resp, ties.method = "first"), nbins = k_sel)
  min_V_cluster <- max(6L, as.integer(floor(0.035 * n_V)))
  v_support <- isTRUE(min(chosen_mix$pi) >= 0.045 && min(v_counts) >= min_V_cluster)
  if (!v_support) {
    return(list(
      tag = tag, columns = columns, status = "EVALUATED_SHORT_CIRCUIT_SUPPORT",
      mu_D = mu_D, sd_D = sd_D, chosen_mix = chosen_mix, null_models = list(),
      V_tier1_eligible = FALSE, V_eligible = FALSE, V_numerical = v_numerical && !any_unconv_mix,
      V_support = FALSE, V_cluster_counts = v_counts,
      V_zero = list(passed = TRUE, note = "continuous_regime"),
      V_contrasts = list(), V_ranking = -1e8
    ))
  }

  null_models <- list(); null_V_scores <- list(); v_contrasts <- list()
  d_tier1 <- min(2L, max(p - 1L, 0L))
  for (d_val in 0:d_tier1) {
    key <- paste0("mvt_null_d", d_val)
    mn <- fit_mvt_with_retry(1L, d_val, "raw",
                             .vi_deterministic_seed(paste(case_id, tag, key, sep = ":"), seed_offset))
    v_numerical <- v_numerical && isTRUE(mn$converged && mn$precision_passed)
    sv <- .vi_predict_mvt_factor_mixture(Z_V, mn)$scores
    null_models[[key]] <- mn; null_V_scores[[key]] <- sv
    c_res <- .vi_paired_contrast(mix_V_scores, sv, 0.05, block_vec = block_V)
    v_contrasts[[key]] <- c_res
    if (!c_res$passed) {
      return(list(
        tag = tag, columns = columns, status = paste0("REJECTED_BY_", toupper(key)),
        mu_D = mu_D, sd_D = sd_D, chosen_mix = chosen_mix, null_models = null_models,
        V_tier1_eligible = FALSE, V_eligible = FALSE, V_numerical = v_numerical && !any_unconv_mix, V_support = TRUE,
        V_cluster_counts = v_counts, V_zero = list(passed = TRUE, note = "continuous_regime"),
        V_contrasts = v_contrasts, V_ranking = c_res$lower
      ))
    }
  }

  lowers <- vapply(v_contrasts, `[[`, numeric(1L), "lower")
  ev_rec <- list(
    tag = tag, columns = columns, status = "TIER1_PASSED",
    mu_D = mu_D, sd_D = sd_D, chosen_mix = chosen_mix,
    null_models = null_models, null_V_scores = null_V_scores,
    mix_V_scores = mix_V_scores, V_tier1_eligible = isTRUE(v_numerical && v_support), V_eligible = FALSE,
    V_numerical = v_numerical, V_support = v_support, V_cluster_counts = v_counts,
    V_zero = list(passed = TRUE, note = "continuous_regime"),
    V_contrasts = v_contrasts, V_ranking = min(lowers)
  )
  if (include_tier2) {
    return(.vi_upgrade_continuous_tier2(case_id, ev_rec, X_all, idx_D, idx_V, seed_offset = seed_offset, max_iter_mvt = max_iter_mvt, block_V = block_V))
  }
  ev_rec
}

.vi_upgrade_continuous_tier2 <- function(case_id, ev_rec, X_all, idx_D, idx_V, seed_offset = 0L, max_iter_mvt = 240L,
                                         block_V = NULL) {
  if (!isTRUE(ev_rec$V_tier1_eligible)) return(ev_rec)
  columns <- ev_rec$columns; tag <- ev_rec$tag
  Z_D <- sweep(sweep(X_all[idx_D, columns, drop = FALSE], 2L, ev_rec$mu_D, "-"), 2L, ev_rec$sd_D, "/")
  Z_V <- sweep(sweep(X_all[idx_V, columns, drop = FALSE], 2L, ev_rec$mu_D, "-"), 2L, ev_rec$sd_D, "/")
  p <- ncol(Z_D)

  null_models <- ev_rec$null_models
  null_V_scores <- ev_rec$null_V_scores
  v_contrasts <- ev_rec$V_contrasts
  mix_V_scores <- ev_rec$mix_V_scores
  v_numerical <- isTRUE(ev_rec$V_numerical)
  d_max <- min(3L, max(p - 1L, 0L))

  if (d_max >= 3L) {
    key <- "mvt_null_d3"
    sd3 <- .vi_deterministic_seed(paste(case_id, tag, key, sep = ":"), seed_offset)
    m3 <- .vi_fit_mvt_factor_mixture(Z_D, k = 1L, d = 3L, fix_gaussian = FALSE, seed_val = sd3, max_iter = max_iter_mvt)
    if (!isTRUE(m3$converged) && max_iter_mvt >= 85L) {
      m3 <- .vi_fit_mvt_factor_mixture(Z_D, k = 1L, d = 3L, fix_gaussian = FALSE, seed_val = sd3, max_iter = 2L * max_iter_mvt)
    }
    v_numerical <- v_numerical && isTRUE(m3$converged && m3$precision_passed)
    sv3 <- .vi_predict_mvt_factor_mixture(Z_V, m3)$scores
    null_models[[key]] <- m3; null_V_scores[[key]] <- sv3
    c3 <- .vi_paired_contrast(mix_V_scores, sv3, 0.05, block_vec = block_V)
    v_contrasts[[key]] <- c3
    if (!c3$passed) {
      ev_rec$status <- "REJECTED_BY_MVT_NULL_D3"; ev_rec$null_models <- null_models
      ev_rec$V_eligible <- FALSE; ev_rec$V_numerical <- v_numerical
      ev_rec$V_contrasts <- v_contrasts; ev_rec$V_ranking <- c3$lower
      return(ev_rec)
    }
  }

  shared_warps <- if (d_max >= 1L) .vi_fit_sas_marginal_warps(Z_D) else NULL
  if (d_max >= 1L) {
    for (d_val in seq_len(min(2L, d_max))) {
      key <- paste0("skew_t_null_d", d_val)
      ms <- .vi_fit_skew_t_factor(Z_D, d = d_val, precomputed_warps = shared_warps, max_iter = max_iter_mvt)
      if (!isTRUE(ms$converged) && max_iter_mvt >= 85L) {
        ms <- .vi_fit_skew_t_factor(Z_D, d = d_val, precomputed_warps = shared_warps, max_iter = 2L * max_iter_mvt)
      }
      v_numerical <- v_numerical && isTRUE(ms$converged && ms$precision_passed)
      svs <- .vi_predict_skew_t_factor(Z_V, ms)
      null_models[[key]] <- ms; null_V_scores[[key]] <- svs
      c_res <- .vi_paired_contrast(mix_V_scores, svs, 0.05, block_vec = block_V)
      v_contrasts[[key]] <- c_res
      if (!c_res$passed) {
        ev_rec$status <- paste0("REJECTED_BY_", toupper(key)); ev_rec$null_models <- null_models
        ev_rec$V_eligible <- FALSE; ev_rec$V_numerical <- v_numerical
        ev_rec$V_contrasts <- v_contrasts; ev_rec$V_ranking <- c_res$lower
        return(ev_rec)
      }
    }
  }

  for (item in list(list(arc = FALSE, nm = "cont_curved_gauss"), list(arc = TRUE, nm = "cont_curved_arc"))) {
    mc <- .vi_fit_curved_t(Z_D, arc_prior = item$arc, maxiter = 180L)
    if (!isTRUE(mc$converged)) mc <- .vi_fit_curved_t(Z_D, arc_prior = item$arc, maxiter = 320L)
    prc <- .vi_predict_curved_t(Z_V, mc)
    null_models[[item$nm]] <- mc; null_V_scores[[item$nm]] <- prc$scores
    v_numerical <- v_numerical && isTRUE(mc$converged && mc$precision_passed && prc$check$passed)
    c_res <- .vi_paired_contrast(mix_V_scores, prc$scores, 0.05, block_vec = block_V)
    v_contrasts[[item$nm]] <- c_res
    if (!c_res$passed) {
      ev_rec$status <- paste0("REJECTED_BY_", toupper(item$nm)); ev_rec$null_models <- null_models
      ev_rec$V_eligible <- FALSE; ev_rec$V_numerical <- v_numerical
      ev_rec$V_contrasts <- v_contrasts; ev_rec$V_ranking <- c_res$lower
      return(ev_rec)
    }
  }

  lowers <- vapply(v_contrasts, `[[`, numeric(1L), "lower")
  all_passed <- all(vapply(v_contrasts, `[[`, logical(1L), "passed"))
  ev_rec$status <- "EVALUATED_FULL_ENVELOPE"
  ev_rec$null_models <- null_models
  ev_rec$null_V_scores <- null_V_scores
  ev_rec$V_eligible <- isTRUE(v_numerical && ev_rec$V_support && all_passed)
  ev_rec$V_numerical <- v_numerical
  ev_rec$V_contrasts <- v_contrasts
  ev_rec$V_ranking <- min(lowers)
  ev_rec
}

.vi_refit_sealed_on_DV_count <- function(case_id, cand, meas_all, counts_all, idx_DV, seed_offset = 0L) {
  cols <- cand$columns; p <- length(cols); tag <- cand$tag
  off_DV_all <- .vi_compute_complement_offset(meas_all, cols, idx_DV)
  if (!is.null(attr(off_DV_all, "valid")) && !isTRUE(attr(off_DV_all, "valid"))) {
    return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
  }
  comp_ok_dv <- attr(off_DV_all, "comp_compatible")
  if (!is.null(comp_ok_dv) && any(!comp_ok_dv[idx_DV])) {
    return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
  }
  Y_DV <- counts_all[idx_DV, cols, drop = FALSE]
  off_DV <- off_DV_all[idx_DV]

  k_sel <- cand$chosen_mix$k; d_sel <- cand$chosen_mix$d
  m_mix <- .vi_fit_nb_factor(
    Y_DV, off_DV, k = k_sel, d = d_sel, init_kind = "raw",
    seed_val = .vi_deterministic_seed(sprintf("%s:%s:DV:mix_k%d_d%d", case_id, tag, k_sel, d_sel), seed_offset)
  )
  if (!(m_mix$converged && m_mix$precision_passed)) {
    return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
  }
  lw_dv <- .vi_unpack_nb(m_mix$theta, p, k_sel, d_sel, m_mix$free_mask)$lw
  if (min(exp(lw_dv)) < 0.045) {
    return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
  }
  m_mix$name <- cand$chosen_mix$name

  new_nulls <- list(); fac_list <- list()
  d_max <- if (p >= 4L) min(3L, max(p - 1L, 0L)) else min(2L, max(p - 1L, 0L))
  for (d_val in 0:d_max) {
    nkey <- paste0("null_d", d_val)
    if (is.null(cand$null_models[[nkey]])) next
    mn <- .vi_fit_nb_factor(
      Y_DV, off_DV, k = 1L, d = d_val, init_kind = "raw",
      seed_val = .vi_deterministic_seed(paste(case_id, tag, "DV", nkey, sep = ":"), seed_offset),
      maxiter_stage1 = 100L, maxiter_stage2 = 120L
    )
    if (!(mn$converged && mn$precision_passed)) {
      return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
    }
    new_nulls[[nkey]] <- mn
    fac_list[[length(fac_list) + 1L]] <- mn
  }

  for (item in list(list(arc = FALSE, nm = "curved_gauss"), list(arc = TRUE, nm = "curved_arc"))) {
    if (!is.null(cand$null_models[[item$nm]])) {
      mc <- .vi_fit_curved_nb(Y_DV, off_DV, fac_list, arc_prior = item$arc, n_starts = 2L, maxiter = 200L)
      if (!mc$precision_passed) {
        return(list(mix = cand$chosen_mix, nulls = cand$null_models, off = cand$offset_all, n_tr = -1L))
      }
      new_nulls[[item$nm]] <- mc
    }
  }
  if (!is.null(cand$null_models[["curved2d_gauss"]])) {
    new_nulls[["curved2d_gauss"]] <- .vi_fit_curved2d_nb(Y_DV, off_DV, fac_list)
  }
  list(mix = m_mix, nulls = new_nulls, off = off_DV_all, n_tr = length(idx_DV))
}

.vi_confirm_on_E <- function(case_id, regime, cand, meas_all, X_all, counts_all, offset_all,
                             idx_D, idx_V, idx_E, alpha_E = 0.05, seed_offset = 0L,
                             block_E = NULL, verify_linear_amd = FALSE) {
  cols <- cand$columns
  n_D <- length(idx_D); n_E <- length(idx_E)
  idx_DV <- c(idx_D, idx_V)

  if (identical(regime, "count")) {
    # Full-row compatibility with D is checked upfront because counts_all[, cols]
    # uses D's full-row quantization; complement-offset compatibility on E is
    # evaluated AFTER selecting off_eval_all (D+V refit vs D fallback) so D's
    # preliminary complement mask never vetoes a valid D+V refitted offset.
    if (!is.null(meas_all$row_compatible) && any(!meas_all$row_compatible[idx_E])) {
      return(list(
        confirmed = FALSE, numerical = FALSE, E_support = FALSE,
        E_cluster_counts = integer(0L),
        E_zero = list(passed = FALSE, note = "E_INCOMPATIBLE_WITH_D_COUNT_REGIME"),
        E_contrasts = list(), failed_nulls_E = "E_INCOMPATIBLE_WITH_D_COUNT_REGIME",
        alpha_E = alpha_E, exposure_source = "incompatible_E_rows",
        offset_eval_all = offset_all
      ))
    }
    if (!is.null(attr(offset_all, "valid")) && !isTRUE(attr(offset_all, "valid"))) {
      return(list(
        confirmed = FALSE, numerical = TRUE, E_support = FALSE,
        E_cluster_counts = integer(0L),
        E_zero = list(passed = FALSE, note = "INSUFFICIENT_COMPLEMENT_EXPOSURE"),
        E_contrasts = list(), failed_nulls_E = "INSUFFICIENT_COMPLEMENT_EXPOSURE",
        alpha_E = alpha_E, exposure_source = as.character(attr(offset_all, "source")),
        offset_eval_all = offset_all
      ))
    }
    rf <- .vi_refit_sealed_on_DV_count(case_id, cand, meas_all, counts_all, idx_DV, seed_offset = seed_offset)
    if (!is.null(attr(rf$off, "valid")) && !isTRUE(attr(rf$off, "valid"))) {
      chosen_mix <- cand$chosen_mix; null_models <- cand$null_models; off_eval_all <- offset_all
      n_train_eff <- n_D
    } else {
      chosen_mix <- rf$mix; null_models <- rf$nulls; off_eval_all <- rf$off
      n_train_eff <- if (rf$n_tr > 0L) rf$n_tr else n_D
    }
    comp_ok_eval <- attr(off_eval_all, "comp_compatible")
    dv_full_ok <- TRUE
    if (rf$n_tr > 0L) {
      rule_dv <- .vi_fit_D_quanta_rule(X_all[idx_DV, , drop = FALSE])
      if (isTRUE(rule_dv$is_count) || isTRUE(meas_all$forced_count)) {
        app_dv_E <- .vi_apply_D_quanta_rule(X_all[idx_E, , drop = FALSE], rule_dv,
                                            forced_count = isTRUE(meas_all$forced_count))
        dv_full_ok <- all(app_dv_E$row_compatible)
      }
    }
    if ((!is.null(comp_ok_eval) && any(!comp_ok_eval[idx_E])) || !isTRUE(dv_full_ok)) {
      return(list(
        confirmed = FALSE, numerical = FALSE, E_support = FALSE,
        E_cluster_counts = integer(0L),
        E_zero = list(passed = FALSE, note = "E_INCOMPATIBLE_WITH_D_COUNT_REGIME"),
        E_contrasts = list(), failed_nulls_E = "E_INCOMPATIBLE_WITH_D_COUNT_REGIME",
        alpha_E = alpha_E, exposure_source = "incompatible_E_rows",
        offset_eval_all = as.double(off_eval_all)
      ))
    }
    exp_src <- if (!is.null(attr(off_eval_all, "source"))) as.character(attr(off_eval_all, "source")) else "complement"
    Y_E <- counts_all[idx_E, cols, drop = FALSE]
    off_E <- off_eval_all[idx_E]
    pr_mix <- .vi_predict_nb_factor(Y_E, off_E, chosen_mix)
    mix_E <- pr_mix$scores; resp_E <- pr_mix$resp
    numerical <- isTRUE(chosen_mix$converged && chosen_mix$precision_passed && pr_mix$check$passed)
    null_E <- list()
    for (nkey in names(null_models)) {
      nm <- null_models[[nkey]]
      pr_n <- if (identical(nm$kind, "curved2d_gauss_nb")) {
        .vi_predict_curved2d_nb(Y_E, off_E, nm)
      } else if (startsWith(nm$kind, "curved")) {
        .vi_predict_curved_nb(Y_E, off_E, nm)
      } else {
        .vi_predict_nb_factor(Y_E, off_E, nm)
      }
      null_E[[nkey]] <- pr_n$scores
      numerical <- numerical && isTRUE(nm$converged && nm$precision_passed && pr_n$check$passed)
    }
    e_zero <- .vi_check_zeros_calibrated(Y_E, off_E, chosen_mix, n_train = n_train_eff)
    k_sel <- chosen_mix$k
    lw_sel <- .vi_unpack_nb(chosen_mix$theta, length(cols), k_sel, chosen_mix$d, chosen_mix$free_mask)$lw
    min_w <- min(exp(lw_sel))
  } else {
    chosen_mix <- cand$chosen_mix; null_models <- cand$null_models
    Z_E <- sweep(sweep(X_all[idx_E, cols, drop = FALSE], 2L, cand$mu_D, "-"), 2L, cand$sd_D, "/")
    pr_mix <- .vi_predict_mvt_factor_mixture(Z_E, chosen_mix)
    mix_E <- pr_mix$scores; resp_E <- pr_mix$resp
    numerical <- isTRUE(chosen_mix$converged && chosen_mix$precision_passed)
    null_E <- list()
    for (nkey in names(null_models)) {
      nm <- null_models[[nkey]]
      numerical <- numerical && isTRUE(nm$converged && nm$precision_passed)
      if (startsWith(nm$kind, "cont_curved")) {
        pr_n <- .vi_predict_curved_t(Z_E, nm)
        null_E[[nkey]] <- pr_n$scores
        numerical <- numerical && isTRUE(pr_n$check$passed)
      } else if (identical(nm$kind, "skew_t_factor")) {
        null_E[[nkey]] <- .vi_predict_skew_t_factor(Z_E, nm)
      } else {
        null_E[[nkey]] <- .vi_predict_mvt_factor_mixture(Z_E, nm)$scores
      }
    }
    e_zero <- list(passed = TRUE, note = "continuous_regime")
    k_sel <- chosen_mix$k
    min_w <- min(chosen_mix$pi)
    exp_src <- "continuous_not_applicable"
    off_eval_all <- numeric(nrow(X_all))
  }

  e_counts <- tabulate(max.col(resp_E, ties.method = "first"), nbins = k_sel)
  min_E_cluster <- max(6L, as.integer(floor(0.035 * n_E)))
  e_support <- isTRUE(min_w >= 0.045 && min(e_counts) >= min_E_cluster)
  e_contrasts <- lapply(null_E, function(se) .vi_paired_contrast(mix_E, se, alpha_E, block_vec = block_E))
  failed_nulls <- names(e_contrasts)[!vapply(e_contrasts, `[[`, logical(1L), "passed")]
  e_linear <- NULL
  if (isTRUE(verify_linear_amd)) {
    X_E_lin <- if (identical(regime, "count")) {
      counts_all[idx_E, cols, drop = FALSE] / exp(as.double(off_eval_all)[idx_E])
    } else {
      X_all[idx_E, cols, drop = FALSE]
    }
    e_linear <- .vi_linear_amd_check(case_id, cand$tag, X_E_lin, seed_offset)
    if (!isTRUE(e_linear$numerical)) {
      numerical <- FALSE
      failed_nulls <- c(failed_nulls, "LINEAR_EUCLIDEAN_AMD_NUMERICALLY_UNRESOLVED_ON_E")
    } else if (!isTRUE(e_linear$passed)) {
      failed_nulls <- c(failed_nulls, "LINEAR_EUCLIDEAN_AMD_NOT_SUPPORTED_ON_E")
    }
  }
  confirmed <- isTRUE(numerical && e_support && e_zero$passed && length(failed_nulls) == 0L)

  res <- list(
    confirmed = confirmed, numerical = numerical, E_support = e_support,
    E_cluster_counts = e_counts, E_zero = e_zero, E_contrasts = e_contrasts,
    failed_nulls_E = failed_nulls, alpha_E = alpha_E,
    exposure_source = exp_src, offset_eval_all = as.double(off_eval_all)
  )
  if (!is.null(e_linear)) res$E_linear_amd <- e_linear
  if (!is.null(block_E)) {
    res$block_aggregation_E <- list(
      n_blocks_E = length(unique(as.character(block_E))),
      per_row_scores_E = list(mixture = as.double(mix_E),
                              nulls = lapply(null_E, as.double)),
      per_block_difference_E = lapply(e_contrasts, function(x) x$block_scores)
    )
  }
  res
}

# Optional held-out check in the geometry that Euclidean AMD will use (linear
# scale, no logarithm and no per-column standardisation): the selected block must
# show AMD above its bulk (Gaussian) reference on the held-out rows alone.
.vi_linear_amd_check <- function(case_id, tag, X_E_lin, seed_offset = 0L) {
  n_E <- nrow(X_E_lin)
  c_max <- min(6L, max(2L, n_E %/% 5L))
  seed <- .vi_deterministic_seed(paste(case_id, tag, "E_lin_amd", sep = ":"), seed_offset)
  tryCatch({
    crv <- .amd_v43_compute_curve_core(
      X_E_lin,
      cfg = list(c_min = 2L, c_max = c_max, n_starts_main = 6L,
                 n_starts_null = 4L, n_null_draws = 7L),
      seed = seed
    )
    ex <- vapply(crv$c_values, function(cv) crv$per_c[[cv]]$amd_bulk_excess, numeric(1L))
    if (!is.finite(crv$spectrum$m_star) || length(ex) == 0L || any(!is.finite(ex))) {
      stop("non-finite linear AMD quantities")
    }
    k <- which.max(ex)
    ok <- isTRUE(max(ex) > 0.0)
    list(status = if (ok) "PASSED" else "INSUFFICIENT_EXCESS",
         passed = ok, numerical = TRUE,
         m_star_E = crv$spectrum$m_star, d_bulk_E = crv$spectrum$d_bulk,
         max_amd_bulk_excess_E = max(ex), c_peak_bulk_excess_E = crv$c_values[[k]],
         note = "permissive exploratory screen: maximum bulk-null AMD excess on E above zero")
  }, error = function(e) {
    list(status = "NUMERICALLY_UNRESOLVED", passed = FALSE, numerical = FALSE,
         m_star_E = NA_real_, d_bulk_E = NA_real_,
         max_amd_bulk_excess_E = NA_real_, c_peak_bulk_excess_E = NA_integer_,
         note = paste0("linear AMD check could not be evaluated: ", conditionMessage(e)))
  })
}

# Allocate whole blocks (families, individuals with repeated measures, batches)
# to D, V and E so that no block contributes to more than one split.
.vi_block_split <- function(block_id, fractions, split_seed = NULL) {
  b <- as.character(block_id)
  ub <- unique(b)
  B <- length(ub)
  if (B < 15L) {
    stop("block_id must define at least 15 distinct blocks so that D, V and E can each hold whole blocks; ",
         "the supplied vector has ", B, ".", call. = FALSE)
  }
  ord <- if (is.null(split_seed)) seq_len(B) else .amd_with_seed(as.integer(split_seed), sample.int(B))
  ub <- ub[ord]
  sizes <- as.integer(table(factor(b, levels = ub)))
  n <- length(b)
  bound1 <- n * fractions[[1L]]
  bound2 <- n * (fractions[[1L]] + fractions[[2L]])
  assign <- integer(B)
  cum <- 0
  for (i in seq_len(B)) {
    mid <- cum + sizes[[i]] / 2
    assign[[i]] <- if (mid <= bound1) 1L else if (mid <= bound2) 2L else 3L
    cum <- cum + sizes[[i]]
  }
  n_blocks <- tabulate(assign, nbins = 3L)
  idx <- lapply(1:3, function(k) which(b %in% ub[assign == k]))
  rows <- vapply(idx, length, integer(1L))
  if (any(n_blocks < c(6L, 4L, 4L)) || any(rows < c(36L, 18L, 18L))) {
    stop("block_id cannot be split into D/V/E with at least 6/4/4 whole blocks and 36/18/18 rows ",
         "(obtained ", paste(n_blocks, collapse = "/"), " blocks and ", paste(rows, collapse = "/"),
         " rows). Supply more blocks or a split_seed that balances block sizes.", call. = FALSE)
  }
  list(idx_D = idx[[1L]], idx_V = idx[[2L]], idx_E = idx[[3L]],
       blocks_D = ub[assign == 1L], blocks_V = ub[assign == 2L], blocks_E = ub[assign == 3L])
}

#' Identify and Non-Circularly Verify Modal-Informative Variables (VI-UNIFIED-2.1.0)
#'
#' Performs strictly non-circular three-way sample-split discovery, validation,
#' and held-out confirmation (`D -> V -> E`) of variable subsets departing from
#' an explicit unimodal factor and curved-manifold null envelope (see Details), in
#' either the discrete/compositional count regime (Negative-Binomial log-linear
#' factor mixtures and 1D/2D curved manifolds with complement cell-exposure
#' offsets \eqn{o_i}) or the continuous regime (Woodbury Multivariate
#' Student-\eqn{t} factor mixtures, Sinh--Arcsinh skew-\eqn{t} warps, and 1D
#' curved Student-\eqn{t} manifolds).
#'
#' In accordance with the `AMDconfigurations` estimand taxonomy, confirmation on
#' `E` certifies departure of the selected variable block from the tested
#' unimodal envelope; it does not by itself claim a specific population mode
#' count \eqn{K_{\mathrm{mode}}} (pass `$X_selected_amd` to `predict_amd()` or
#' `compute_amd_curve()` for trajectory and modal-count analysis), nor does it
#' certify absence of signal in unselected variables.
#'
#' @param data Numeric matrix or data frame (`N >= 120` observations in rows,
#'   `P >= 8` variables in columns).
#' @param case_id Character label used for deterministic sub-model seeding.
#' @param regime Measurement regime: `"auto"` (default lattice/quanta detection),
#'   `"count"`, or `"continuous"`.
#' @param exposure Optional positive numeric vector of length `nrow(data)` giving
#'   known observation/cell totals \eqn{L_i} in the count regime.
#' @param split_sizes Optional integer vector `c(n_D, n_V, n_E)` with each split
#'   `>= 40` and `sum(split_sizes) <= nrow(data)`. Defaults to a `60% / 20% / 20%`
#'   partition.
#' @param split_seed Optional integer seed. When `NULL` (default, matching the
#'   `VI-UNIFIED-2.1.0` benchmark protocol), contiguous row blocks `1:n_D`,
#'   `(n_D+1):(n_D+n_V)`, `(n_D+n_V+1):(n_D+n_V+n_E)` are used. Supply an
#'   integer (e.g. `split_seed = 2026L`) whenever input rows may be ordered by
#'   group, batch, or time (caller's RNG state is preserved).
#' @param max_directions Integer maximum candidate modal directions on `D`
#'   (default `6L`).
#' @param seed Optional integer offset added to deterministic sub-model seeds
#'   (`0L` by default).
#' @param block_id Optional vector of length `nrow(data)` identifying blocks of
#'   non-independent rows (genetic family, individual with repeated measures,
#'   batch, plate). When supplied, `D`, `V` and `E` are built from whole blocks
#'   (no block contributes to two splits; at least 15 blocks are required, with
#'   at least 6/4/4 blocks and 36/18/18 rows in `D`/`V`/`E`), `split_sizes`
#'   acts as target proportions, and the paired contrasts in `V` and `E` average
#'   the score differences within each block and use blocks - 1 degrees of
#'   freedom. Per-row and per-block scores of `E` are stored in
#'   `$audit$E_confirmations[[k]]$E_result$block_aggregation_E`. Supply
#'   `split_seed` if rows are ordered by block. `NULL` (default) keeps the
#'   row-level behaviour of earlier versions.
#' @param discovery_scale `"stabilized"` (default, as in `VI-UNIFIED-2.1.0`)
#'   searches candidate blocks in `D` on stabilised views (logarithm and column
#'   standardisation in the count regime; robust/rank views in the continuous
#'   regime). `"linear"` searches in the linear scale that Euclidean AMD will
#'   use, without logarithms or per-column standardisation, with an additional
#'   view in which leading unimodal axes (megafactors) are deflated. The
#'   generative verification on `V` and `E` is unchanged.
#' @param verify_linear_amd Logical, default `FALSE`. If `TRUE`, the selected
#'   block must in addition show AMD above its bulk Gaussian reference, in
#'   linear scale with the spectral-adaptive `m*`, on the held-out rows of `E`
#'   alone (a permissive diagnostic gate: maximum bulk-null AMD excess above
#'   zero). The result is stored in `E_linear_amd`.
#'
#' @details
#' **Exposure offsets (count regime).** During candidate discovery in `D` and
#' validation in `V`, complement-exposure offsets are anchored strictly on `D`.
#' Before the single confirmation on `E`, the sealed model is refitted on the
#' union `D` + `V` with offsets recomputed on `D` + `V` (falling back to the
#' `D`-anchored offsets if that refit is not usable). A user-supplied `exposure`
#' anchor mean is computed exclusively on `D` (or on `D` + `V` for the refit)
#' and never includes rows of `E`, whatever the units; representability checks
#' (`|offset| <= 300` natural-log units and finite `counts / exposure` rates)
#' verify all rows to be processed, so an extreme `E` exposure exceeding 300
#' natural-log units from the `D` + `V` anchor triggers fallback to the
#' `D`-anchored offsets.
#' Internal pruning on `D` partitions whole blocks (balanced by block size) when
#' `block_id` is given and keeps the unpruned block rather than splitting a block
#' if two whole-block folds of at least four rows cannot be formed.
#' `$X_selected_amd` uses the offsets of the evaluation that confirmed the
#' block. `$X_selected_linear` equals the selected counts divided by the user's
#' `exposure` when one is supplied, and the counts divided by the confirmed
#' (geometric-mean normalised) complement exposure otherwise; it is ready for
#' `compute_amd_curve(..., m = "adaptive", scale_data = FALSE)`.
#'
#' **Null envelope.** Depending on the regime and on the number of variables
#' (at least four for the larger families), the search compares the mixture
#' with up to seven (count) or eight (continuous) unimodal specifications:
#' factor models of dimension 0 to 3, one-dimensional curved manifolds with and
#' without an arc prior, a two-dimensional curved manifold (counts) and, for
#' continuous data, skew-t factor warps. Confirmation certifies departure from
#' *those* specifications at the stated numerical adequacy and under the
#' assumptions of the paired contrasts; it is not a certificate against every
#' possible unimodal model.
#'
#' **Independent units.** Rows of the same individual, family or batch are not
#' independent. With `block_id`, blocks are the independent units: the minimum is
#' 15 blocks (6/4/4 in `D`/`V`/`E`), so a study with, say, six repeatedly sampled
#' trees has six independent units and cannot be analysed with this function.
#' The contrast with few blocks (four or five in `V` or `E`) has very low power
#' and relies on a t approximation for block means. Internal steps that fit and
#' score on `D` use whole blocks for their two folds when `block_id` is given.
#'
#' **Linear mode and linear check.** `discovery_scale = "linear"` keeps the
#' linear geometry in the search of candidate blocks and in the internal pruning
#' on `D` (no logarithm, no per-column standardisation; one global scale), and the
#' full unpruned block is always among the proposals evaluated on `V`. The
#' generative verification on `V` and `E` is the same as in the default mode.
#' `verify_linear_amd` is a permissive exploratory screen (maximum AMD excess over
#' a bulk Gaussian reference above zero), not a calibrated test; if it cannot be
#' evaluated numerically, `numerically_resolved` becomes `FALSE`.
#'
#' @return An S3 object of class `"amd_vi_verification"` containing `status`,
#'   `signal_supported`, `regime`, `variable_exposure`, `selected_indices`
#'   (1-based), `selected_names`, `secondary_scale_separated_indices`,
#'   `X_selected`, `X_selected_amd` (exposure-stabilized, when
#'   `regime == "count"`, with the confirmed offsets: anchored on `D` + `V` when
#'   the sealed refit supplies the confirmation, or on `D` if the `D`-only
#'   fallback is used), `X_selected_linear` (counts divided by
#'   the user's exposure, or by the confirmed complement exposure when none was
#'   supplied; the raw selected columns in the continuous regime; `NULL` without
#'   confirmation), `split_indices`,
#'   `numerically_resolved`,
#'   `estimand_boundaries`, and `audit`.
#' @examples
#' set.seed(123)
#' X_null <- matrix(rnorm(120 * 8), nrow = 120, ncol = 8)
#' vi_null <- identify_vi_amd(X_null, max_directions = 1L)
#' vi_null$signal_supported
#'
#' \donttest{
#' X <- matrix(rnorm(135 * 10), nrow = 135, ncol = 10)
#' g <- sample.int(2L, 135, replace = TRUE)
#' X[, 1:5] <- X[, 1:5] + ifelse(g == 1L, -4.0, 4.0)
#' vi <- identify_vi_amd(X, max_directions = 1L)
#' vi$selected_indices
#' }
#' @export
identify_vi_amd <- function(data,
                            case_id = "amd_vi_case",
                            regime = c("auto", "count", "continuous"),
                            exposure = NULL,
                            split_sizes = NULL,
                            split_seed = NULL,
                            max_directions = 6L,
                            seed = 0L,
                            block_id = NULL,
                            discovery_scale = c("stabilized", "linear"),
                            verify_linear_amd = FALSE) {
  .preserve_caller_rng({
  t0 <- proc.time()[["elapsed"]]
  regime_arg <- match.arg(regime)
  discovery_scale <- match.arg(discovery_scale)
  if (length(verify_linear_amd) != 1L || is.na(verify_linear_amd) || !is.logical(verify_linear_amd)) {
    stop("verify_linear_amd must be TRUE or FALSE.", call. = FALSE)
  }
  force_reg <- if (identical(regime_arg, "auto")) NULL else regime_arg

  if (!is.matrix(data) && !is.data.frame(data)) {
    stop("data must be a numeric matrix or data frame.", call. = FALSE)
  }
  X_arr <- as.matrix(data)
  if (!is.numeric(X_arr) || any(!is.finite(X_arr))) {
    stop("data must contain only finite numeric values.", call. = FALSE)
  }
  storage.mode(X_arr) <- "double"
  n <- nrow(X_arr); p <- ncol(X_arr)
  if (n < 120L || p < 8L) {
    stop("identify_vi_amd requires at least 120 rows (for non-circular D/V/E splits) and 8 columns.", call. = FALSE)
  }

  if (is.null(split_sizes)) {
    if (n == 1200L) {
      n_D <- 720L; n_V <- 240L; n_E <- 240L
    } else {
      n_D <- as.integer(round(0.60 * n))
      n_V <- as.integer(round((n - n_D) / 2.0))
      n_E <- n - n_D - n_V
    }
  } else {
    split_sizes <- as.integer(split_sizes)
    if (length(split_sizes) != 3L || any(split_sizes < 40L) || sum(split_sizes) > n) {
      stop("split_sizes must be an integer vector c(n_D, n_V, n_E) with each >= 40 and sum <= nrow(data).", call. = FALSE)
    }
    n_D <- split_sizes[[1L]]; n_V <- split_sizes[[2L]]; n_E <- split_sizes[[3L]]
  }

  use_blocks <- !is.null(block_id)
  block_V <- NULL
  block_E <- NULL
  block_split <- NULL
  if (use_blocks) {
    if (length(block_id) != n || anyNA(block_id)) {
      stop("block_id must have one non-missing entry per row of data.", call. = FALSE)
    }
    tot_split <- as.double(n_D + n_V + n_E)
    bs <- .vi_block_split(block_id, c(n_D, n_V, n_E) / tot_split, split_seed)
    idx_D <- bs$idx_D
    idx_V <- bs$idx_V
    idx_E <- bs$idx_E
    b_chr <- as.character(block_id)
    block_V <- b_chr[idx_V]
    block_E <- b_chr[idx_E]
    block_split <- list(
      n_blocks = length(unique(b_chr)),
      n_blocks_D = length(bs$blocks_D), n_blocks_V = length(bs$blocks_V),
      n_blocks_E = length(bs$blocks_E),
      blocks_D = bs$blocks_D, blocks_V = bs$blocks_V, blocks_E = bs$blocks_E
    )
  } else {
    perm <- if (is.null(split_seed)) {
      seq_len(n)
    } else {
      .amd_with_seed(as.integer(split_seed), sample.int(n))
    }
    idx_D <- perm[seq_len(n_D)]
    idx_V <- perm[(n_D + 1L):(n_D + n_V)]
    idx_E <- perm[(n_D + n_V + 1L):(n_D + n_V + n_E)]
  }
  seed_off <- if (is.null(seed)) 0L else as.integer(seed)

  meas_all <- .vi_detect_measurement_regime(X_arr, idx_D, explicit_exposure = exposure, force_regime = force_reg)
  reg_use <- meas_all$regime
  counts_all <- meas_all$counts

  meas_D <- list(
    regime = reg_use,
    counts = if (is.null(counts_all)) NULL else counts_all[idx_D, , drop = FALSE],
    variable_exposure = meas_all$variable_exposure,
    base_offset = meas_all$base_offset[idx_D]
  )

  catalog_D <- .vi_discover_candidate_blocks(X_arr[idx_D, , drop = FALSE], meas_D, max_directions = as.integer(max_directions),
                                             discovery_scale = discovery_scale)
  screening_pool <- sort.int(unique(unlist(lapply(catalog_D$blocks, `[[`, "columns"))))

  has_vec <- function(lst, v) any(vapply(lst, function(u) identical(as.integer(u), as.integer(v)), logical(1L)))
  block_results <- vector("list", length(catalog_D$blocks))

  for (b_i in seq_along(catalog_D$blocks)) {
    b <- catalog_D$blocks[[b_i]]
    bid <- b$block_id
    b_cols <- as.integer(b$columns)
    off_b <- if (identical(reg_use, "count")) .vi_compute_complement_offset(meas_all, b_cols, idx_D) else numeric(n)

    pruned_props <- if (identical(reg_use, "count")) {
      .vi_prune_count_support_on_D(counts_all[idx_D, b_cols, drop = FALSE], off_b[idx_D], b_cols,
                                   seed_val = .vi_deterministic_seed(paste(case_id, bid, "prune", sep = ":"), seed_off),
                                   discovery_scale = discovery_scale,
                                   block_D = if (use_blocks) b_chr[idx_D] else NULL)
    } else {
      .vi_prune_continuous_support_on_D(X_arr[idx_D, b_cols, drop = FALSE], b_cols,
                                        seed_val = .vi_deterministic_seed(paste(case_id, bid, "prune", sep = ":"), seed_off),
                                        discovery_scale = discovery_scale,
                                        block_D = if (use_blocks) b_chr[idx_D] else NULL)
    }

    prop_list <- list()
    min_prop_len <- 4L
    source_props <- if (any(lengths(pruned_props) >= min_prop_len)) pruned_props else b$proposals
    for (pr in source_props) {
      pr_s <- sort.int(unique(as.integer(pr)))
      if (length(pr_s) >= min_prop_len) {
        vars_D <- apply(X_arr[idx_D, pr_s, drop = FALSE], 2L, stats::var)
        med_v <- stats::median(vars_D)
        core_s <- pr_s[vars_D <= 12.0 * max(med_v, 1e-30)]
        # The variance-trimmed core is a stabilised-scale heuristic; the linear
        # discovery mode keeps high-amplitude variables in the proposal.
        if (!identical(discovery_scale, "linear") &&
            length(core_s) >= min_prop_len && length(core_s) < length(pr_s) && !has_vec(prop_list, core_s)) {
          prop_list[[length(prop_list) + 1L]] <- core_s
        }
        if (!has_vec(prop_list, pr_s)) {
          prop_list[[length(prop_list) + 1L]] <- pr_s
        }
      }
      if (length(prop_list) >= 3L) break
    }
    if (length(prop_list) == 0L) prop_list <- list(b_cols)

    evals <- vector("list", min(3L, length(prop_list)))
    for (p_idx in seq_along(evals)) {
      cols_p <- prop_list[[p_idx]]
      off_p <- if (identical(reg_use, "count")) .vi_compute_complement_offset(meas_all, cols_p, idx_D) else numeric(n)
      ptag <- paste0(bid, "_p", p_idx - 1L)
      ev <- if (identical(reg_use, "count")) {
        .vi_evaluate_count_support(case_id, ptag, cols_p, counts_all, off_p, idx_D, idx_V, include_tier2 = FALSE, seed_offset = seed_off, row_compatible = meas_all$row_compatible, block_V = block_V)
      } else {
        .vi_evaluate_continuous_support(case_id, ptag, cols_p, X_arr, idx_D, idx_V, include_tier2 = FALSE, seed_offset = seed_off, block_V = block_V)
      }
      ev$offset_all <- off_p
      evals[[p_idx]] <- ev
    }

    elig_idx <- which(vapply(evals, function(e) isTRUE(e$V_tier1_eligible), logical(1L)))
    if (length(elig_idx) > 0L) {
      sub_e <- evals[elig_idx]
      ord_e <- order(-vapply(sub_e, .vi_v_parsimony_score, numeric(1L)), vapply(sub_e, function(e) length(e$columns), integer(1L)))
      chosen_ev <- sub_e[[ord_e[[1L]]]]
    } else {
      chosen_ev <- evals[[which.max(vapply(evals, .vi_v_parsimony_score, numeric(1L)))]]
    }

    block_results[[b_i]] <- list(
      block_id = bid, kind = b$kind, view = b$view,
      initial_columns = b_cols, chosen_eval = chosen_ev,
      all_proposals_numerical = all(vapply(evals, function(e) isTRUE(e$V_numerical), logical(1L)))
    )
  }

  t1_idx <- which(vapply(block_results, function(br) isTRUE(br$chosen_eval$V_tier1_eligible), logical(1L)))
  if (length(t1_idx) > 0L) {
    ord_t1 <- t1_idx[order(
      -vapply(block_results[t1_idx], function(br) .vi_v_parsimony_score(br$chosen_eval), numeric(1L)),
      vapply(block_results[t1_idx], function(br) length(br$chosen_eval$columns), integer(1L))
    )]
    t2_idx <- ord_t1[seq_len(min(2L, length(ord_t1)))]
    if (length(ord_t1) >= 3L) {
      for (cand_i in ord_t1[3:length(ord_t1)]) {
        c_ex <- block_results[[cand_i]]$chosen_eval$columns
        low_ov <- all(vapply(t2_idx, function(prev_i) {
          cp <- block_results[[prev_i]]$chosen_eval$columns
          length(intersect(c_ex, cp)) / max(length(union(c_ex, cp)), 1L) < 0.30
        }, logical(1L)))
        if (low_ov) { t2_idx <- c(t2_idx, cand_i); break }
      }
    }
    for (bi_up in t2_idx) {
      ev_cur <- block_results[[bi_up]]$chosen_eval
      ev_up <- if (identical(reg_use, "count")) {
        .vi_upgrade_count_tier2(case_id, ev_cur, counts_all, ev_cur$offset_all, idx_D, idx_V, seed_offset = seed_off, block_V = block_V)
      } else {
        .vi_upgrade_continuous_tier2(case_id, ev_cur, X_arr, idx_D, idx_V, seed_offset = seed_off, block_V = block_V)
      }
      ev_up$offset_all <- ev_cur$offset_all
      block_results[[bi_up]]$chosen_eval <- ev_up
      block_results[[bi_up]]$all_proposals_numerical <- block_results[[bi_up]]$all_proposals_numerical && isTRUE(ev_up$V_numerical)
    }
  }

  vq_idx <- which(vapply(block_results, function(br) isTRUE(br$chosen_eval$V_eligible), logical(1L)))
  if (length(vq_idx) > 0L) {
    vq_idx <- vq_idx[order(
      -vapply(block_results[vq_idx], function(br) .vi_v_parsimony_score(br$chosen_eval), numeric(1L)),
      vapply(block_results[vq_idx], function(br) length(br$chosen_eval$columns), integer(1L))
    )]
  }

  sealed_for_E <- list()
  secondary_scale_blocks <- list()

  if (length(vq_idx) > 0L) {
    primary <- block_results[[vq_idx[[1L]]]]$chosen_eval
    primary_cols <- as.integer(primary$columns)

    if (length(vq_idx) >= 2L) {
      for (ex_i in vq_idx[-1L]) {
        ev2 <- block_results[[ex_i]]$chosen_eval
        cols2 <- as.integer(ev2$columns)
        new_cols <- sort.int(setdiff(cols2, primary_cols))
        if (length(new_cols) < 4L) next

        vars_base <- apply(X_arr[idx_V, primary_cols, drop = FALSE], 2L, stats::var)
        vars_new <- apply(X_arr[idx_V, new_cols, drop = FALSE], 2L, stats::var)
        vars_2 <- apply(X_arr[idx_V, cols2, drop = FALSE], 2L, stats::var)
        var_ratio <- mean(vars_new) / max(mean(vars_base), 1e-30)
        trace_ratio <- sum(vars_2) / max(sum(vars_base), 1e-30)

        if (var_ratio >= 0.20 && var_ratio <= 4.0 && trace_ratio <= 4.0) {
          if (length(new_cols) < length(cols2)) {
            off_del <- if (identical(reg_use, "count")) .vi_compute_complement_offset(meas_all, new_cols, idx_D) else numeric(n)
            ev_del <- if (identical(reg_use, "count")) {
              .vi_evaluate_count_support(case_id, "delta_increment", new_cols, counts_all, off_del, idx_D, idx_V, include_tier2 = TRUE, seed_offset = seed_off, row_compatible = meas_all$row_compatible, block_V = block_V)
            } else {
              .vi_evaluate_continuous_support(case_id, "delta_increment", new_cols, X_arr, idx_D, idx_V, include_tier2 = TRUE, seed_offset = seed_off, block_V = block_V)
            }
            if (!isTRUE(ev_del$V_eligible)) next
          }
          merged_cols <- sort.int(union(primary_cols, new_cols))
          if (length(merged_cols) <= 96L) {
            off_m <- if (identical(reg_use, "count")) .vi_compute_complement_offset(meas_all, merged_cols, idx_D) else numeric(n)
            ev_m <- if (identical(reg_use, "count")) {
              .vi_evaluate_count_support(case_id, "merged_union", merged_cols, counts_all, off_m, idx_D, idx_V, include_tier2 = TRUE, seed_offset = seed_off, row_compatible = meas_all$row_compatible, block_V = block_V)
            } else {
              .vi_evaluate_continuous_support(case_id, "merged_union", merged_cols, X_arr, idx_D, idx_V, include_tier2 = TRUE, seed_offset = seed_off, block_V = block_V)
            }
            ev_m$offset_all <- off_m
            if (isTRUE(ev_m$V_eligible)) {
              primary <- ev_m
              primary_cols <- merged_cols
            }
          }
        } else {
          if (length(secondary_scale_blocks) == 0L && length(intersect(cols2, primary_cols)) == 0L) {
            secondary_scale_blocks[[1L]] <- list(eval = ev2, var_ratio = var_ratio, trace_ratio = trace_ratio)
          }
        }
      }
    }

    sealed_for_E[[1L]] <- list(role = "primary", eval = primary)
    if (length(secondary_scale_blocks) >= 1L) {
      sealed_for_E[[2L]] <- list(role = "secondary_scale_separated",
                                 eval = secondary_scale_blocks[[1L]]$eval,
                                 var_ratio = secondary_scale_blocks[[1L]]$var_ratio)
    }
  }

  alpha_E <- 0.05 / max(as.double(length(sealed_for_E)), 1.0)
  confirmed_primary_cols <- integer(0L)
  confirmed_primary_off <- NULL
  confirmed_primary_exp_src <- if (identical(reg_use, "count")) {
    if (isTRUE(meas_all$has_external_exposure)) "external_exposure"
    else if (isTRUE(meas_all$variable_exposure)) "strict_complement_exposure"
    else "constant_exposure"
  } else "continuous_not_applicable"
  confirmed_secondary <- list()
  confirmed_secondary_offs <- list()
  confirmed_secondary_srcs <- character(0L)
  e_details <- list()
  overall_numerical <- if (length(sealed_for_E) > 0L) {
    all(vapply(sealed_for_E, function(it) isTRUE(it$eval$V_numerical), logical(1L)))
  } else {
    all(vapply(block_results, function(br) isTRUE(br$all_proposals_numerical && br$chosen_eval$V_numerical), logical(1L)))
  }

  for (s_i in seq_along(sealed_for_E)) {
    item <- sealed_for_E[[s_i]]
    ev <- item$eval
    e_res <- .vi_confirm_on_E(case_id, reg_use, ev, meas_all, X_arr, counts_all, ev$offset_all,
                              idx_D, idx_V, idx_E, alpha_E = alpha_E, seed_offset = seed_off,
                              block_E = block_E, verify_linear_amd = verify_linear_amd)
    overall_numerical <- overall_numerical && isTRUE(e_res$numerical)
    rec <- list(
      role = item$role, tag = ev$tag, columns = as.integer(ev$columns),
      chosen_mixture_name = ev$chosen_mix$name,
      chosen_k = ev$chosen_mix$k, chosen_d = ev$chosen_mix$d,
      V_ranking = ev$V_ranking, E_result = e_res
    )
    if (!is.null(item$var_ratio)) rec$euclidean_var_ratio_vs_primary <- item$var_ratio
    e_details[[s_i]] <- rec
    if (isTRUE(e_res$confirmed)) {
      if (identical(item$role, "primary")) {
        confirmed_primary_cols <- as.integer(ev$columns)
        confirmed_primary_off <- e_res$offset_eval_all
        confirmed_primary_exp_src <- e_res$exposure_source
      } else {
        confirmed_secondary[[length(confirmed_secondary) + 1L]] <- as.integer(ev$columns)
        confirmed_secondary_offs[[length(confirmed_secondary_offs) + 1L]] <- e_res$offset_eval_all
        confirmed_secondary_srcs <- c(confirmed_secondary_srcs, e_res$exposure_source)
      }
    }
  }

  if (length(confirmed_primary_cols) == 0L && length(confirmed_secondary) > 0L) {
    confirmed_primary_cols <- confirmed_secondary[[1L]]
    confirmed_primary_off <- confirmed_secondary_offs[[1L]]
    confirmed_primary_exp_src <- confirmed_secondary_srcs[[1L]]
    confirmed_secondary <- confirmed_secondary[-1L]
  }

  alarm <- length(confirmed_primary_cols) > 0L
  status <- if (alarm) {
    "E_CONFIRMED"
  } else if (length(sealed_for_E) > 0L) {
    "E_NOT_CONFIRMED"
  } else {
    "ABSTAIN_NO_V_QUALIFIED_BLOCK"
  }

  col_names <- colnames(X_arr)
  selected_names <- if (alarm && !is.null(col_names)) col_names[confirmed_primary_cols] else NULL
  X_sel_raw <- if (alarm) X_arr[, confirmed_primary_cols, drop = FALSE] else NULL
  off_for_amd <- if (alarm && identical(reg_use, "count")) {
    if (!is.null(confirmed_primary_off)) as.double(confirmed_primary_off)
    else as.double(.vi_compute_complement_offset(meas_all, confirmed_primary_cols, idx_D))
  } else NULL
  X_sel_amd <- if (alarm) {
    if (identical(reg_use, "count")) {
      C_sel <- counts_all[, confirmed_primary_cols, drop = FALSE]
      exp_scale <- exp(off_for_amd)
      out_m <- log((C_sel / exp_scale) + 0.375)
      colnames(out_m) <- selected_names
      rownames(out_m) <- rownames(X_arr)
      out_m
    } else {
      X_sel_raw
    }
  } else NULL
  X_sel_linear <- if (alarm) {
    if (identical(reg_use, "count")) {
      C_lin <- counts_all[, confirmed_primary_cols, drop = FALSE]
      out_l <- if (isTRUE(meas_all$has_external_exposure)) {
        # explicit exposure: counts divided by the user's own exposure values
        C_lin / as.double(meas_all$base_exposure)
      } else {
        C_lin / exp(off_for_amd)
      }
      colnames(out_l) <- selected_names
      rownames(out_l) <- rownames(X_arr)
      out_l
    } else {
      X_sel_raw
    }
  } else NULL

  block_summaries <- lapply(block_results, function(br) {
    evc <- br$chosen_eval
    vc <- if (!is.null(evc$V_contrasts) && length(evc$V_contrasts) > 0L) {
      vapply(evc$V_contrasts, function(cv) round(as.double(cv$lower), 4L), numeric(1L))
    } else numeric(0L)
    list(
      block_id = br$block_id, kind = br$kind, view = br$view,
      initial_size = length(br$initial_columns), initial_columns = br$initial_columns,
      chosen_size = length(evc$columns), chosen_columns = evc$columns,
      V_status = as.character(evc$status), V_eligible = isTRUE(evc$V_eligible),
      V_ranking = as.double(evc$V_ranking), V_numerical = isTRUE(evc$V_numerical),
      V_zero_passed = if (!is.null(evc$V_zero)) isTRUE(evc$V_zero$passed) else NA,
      V_contrasts_lower = vc
    )
  })

  elapsed <- proc.time()[["elapsed"]] - t0
  structure(
    list(
      case_id = as.character(case_id),
      status = status,
      signal_supported = alarm,
      regime = reg_use,
      variable_exposure = isTRUE(meas_all$variable_exposure),
      selected_indices = confirmed_primary_cols,
      selected_names = selected_names,
      secondary_scale_separated_indices = confirmed_secondary,
      X_selected = X_sel_raw,
      X_selected_amd = X_sel_amd,
      X_selected_linear = X_sel_linear,
      split_indices = list(D = idx_D, V = idx_V, E = idx_E),
      numerically_resolved = isTRUE(overall_numerical),
      estimand_boundaries = list(
        confirms_departure_from_tested_unimodal_envelope = TRUE,
        modal_count_claim = FALSE,
        certificate_for_unselected_variables = FALSE
      ),
      audit = list(
        protocol = "VI-UNIFIED-2.1.0",
        screening_pool = screening_pool,
        n_blocks_tested = length(block_results),
        n_V_qualified_blocks = length(vq_idx),
        V_sealed_count = length(sealed_for_E),
        E_confirmations = e_details,
        exposure_source = confirmed_primary_exp_src,
        exposure_offset_confirmed = off_for_amd,
        block_summaries = block_summaries,
        discovery_scale = discovery_scale,
        verify_linear_amd = verify_linear_amd,
        block_split = block_split,
        seconds = elapsed
      )
    ),
    class = "amd_vi_verification"
  )
  })
}

#' Print an informative-variable verification result
#' @param x An object of class `"amd_vi_verification"`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.amd_vi_verification <- function(x, ...) {
  cat("AMD Non-Circular Informative-Variable Verification (VI-UNIFIED-2.1.0)\n")
  cat(sprintf("  Case ID             : %s\n", x$case_id))
  cat(sprintf("  Measurement regime  : %s (variable exposure: %s)\n",
              x$regime, if (isTRUE(x$variable_exposure)) "yes" else "no"))
  cat(sprintf("  Split sizes (D/V/E) : %d / %d / %d\n",
              length(x$split_indices$D), length(x$split_indices$V), length(x$split_indices$E)))
  cat(sprintf("  Decision status     : %s (signal_supported = %s)\n",
              x$status, if (isTRUE(x$signal_supported)) "TRUE" else "FALSE"))
  if (isTRUE(x$signal_supported)) {
    cat(sprintf("  Confirmed variables : %d selected [%s]\n",
                length(x$selected_indices),
                paste(utils::head(x$selected_indices, 12L), collapse = ", ")))
  } else {
    cat("  Confirmed variables : 0 (abstained / not confirmed against unimodal envelope)\n")
  }
  cat(sprintf("  Numerically resolved: %s (%.2f s)\n",
              if (isTRUE(x$numerically_resolved)) "TRUE" else "FALSE",
              x$audit$seconds))
  cat("  Note: confirms departure of selected block from tested unimodal envelope;\n")
  cat("        pass `$X_selected_amd` to `predict_amd()` for modal-count estimation.\n")
  invisible(x)
}

#' Summarise an informative-variable verification result
#' @param object An object of class `"amd_vi_verification"`.
#' @param ... Unused.
#' @return An object of class `"summary.amd_vi_verification"`.
#' @export
summary.amd_vi_verification <- function(object, ...) {
  structure(
    list(
      case_id = object$case_id,
      status = object$status,
      signal_supported = object$signal_supported,
      regime = object$regime,
      variable_exposure = object$variable_exposure,
      n_selected = length(object$selected_indices),
      selected_indices = object$selected_indices,
      selected_names = object$selected_names,
      n_blocks_tested = object$audit$n_blocks_tested,
      n_V_qualified_blocks = object$audit$n_V_qualified_blocks,
      numerically_resolved = object$numerically_resolved,
      block_table = do.call(rbind, lapply(object$audit$block_summaries, function(bs) {
        data.frame(
          block_id = bs$block_id,
          kind = bs$kind,
          view = bs$view,
          initial_size = bs$initial_size,
          chosen_size = bs$chosen_size,
          V_status = bs$V_status,
          V_eligible = bs$V_eligible,
          V_ranking = round(bs$V_ranking, 4L),
          stringsAsFactors = FALSE
        )
      }))
    ),
    class = "summary.amd_vi_verification"
  )
}

#' Print a summary of an informative-variable verification result
#' @param x An object of class `"summary.amd_vi_verification"`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.summary.amd_vi_verification <- function(x, ...) {
  cat(sprintf("Summary of VI-UNIFIED-2.1.0 Verification [%s]: %s (%d variables confirmed)\n",
              x$case_id, x$status, x$n_selected))
  if (!is.null(x$block_table) && nrow(x$block_table) > 0L) {
    print(x$block_table, row.names = FALSE)
  }
  invisible(x)
}
