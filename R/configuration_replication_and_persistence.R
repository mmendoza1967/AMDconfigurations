# Frozen out-of-sample projection, replication comparison and centred paired
# persistence (AMDconfigurations 0.6.0).

# -- helpers ------------------------------------------------------------------

.amd_frozen_reference <- function(reference, c = NULL) {
  if (inherits(reference, "amd_curve")) {
    if (.amd_curve_schema(reference) != "current" || is.null(reference$selected_fits)) {
      stop("reference must be a current amd_curve with selected_fits; recompute legacy curves.",
           call. = FALSE)
    }
    if (is.null(c) || length(c) != 1L || !is.finite(c) || c < 2 || c != floor(c)) {
      stop("c must be one explicit integer >= 2 when reference is an amd_curve.", call. = FALSE)
    }
    key <- as.character(as.integer(c))
    if (!key %in% names(reference$selected_fits)) {
      stop("c = ", c, " was not evaluated in the supplied AMD curve.", call. = FALSE)
    }
    fit <- reference$selected_fits[[key]]
    return(list(centers = as.matrix(fit$centers), c = as.integer(c), settings = reference$settings,
                cluster = fit$cluster, membership = as.matrix(fit$membership),
                objective = as.double(fit$objective)))
  }
  if (inherits(reference, "amd_assignment")) {
    if (!is.null(c) && as.integer(c) != as.integer(reference$c)) {
      stop("c does not match the resolution stored in the amd_assignment.", call. = FALSE)
    }
    if (is.null(reference$centers) || is.null(reference$settings)) {
      stop("the amd_assignment lacks centers or settings.", call. = FALSE)
    }
    return(list(centers = as.matrix(reference$centers), c = as.integer(reference$c),
                settings = reference$settings, cluster = reference$cluster,
                membership = if (is.null(reference$membership)) NULL else as.matrix(reference$membership),
                objective = if (is.null(reference$objective)) NA_real_ else as.double(reference$objective)))
  }
  stop("reference must be an amd_curve or an amd_assignment.", call. = FALSE)
}

# Align a matrix with the variables retained by the reference analysis and apply
# the FROZEN centring/scaling of that analysis (never the new sample's own).
# Variable matching is by name whenever both sides are named (missing, empty or
# duplicated names are errors); positions are used only when no names exist.
# For reference observations (is_reference_data = TRUE) the rows are recovered
# exactly as they entered the fit (incomplete rows removed before any variable
# preselection).
.amd_align_to_reference <- function(newdata, settings, apply_scaling = TRUE,
                                    reference = NULL, is_reference_data = FALSE,
                                    arg_name = "newdata") {
  if (!is.matrix(newdata) && !is.data.frame(newdata)) {
    stop(arg_name, " must be a numeric matrix or data frame.", call. = FALSE)
  }
  X <- as.matrix(newdata)
  if (!is.numeric(X)) stop(arg_name, " must contain only numeric variables.", call. = FALSE)
  if (!is.null(colnames(X)) &&
      (any(is.na(colnames(X))) || any(!nzchar(colnames(X))) || anyDuplicated(colnames(X)) > 0L)) {
    stop(arg_name, " has empty or duplicate column names; variable alignment is ambiguous.",
         call. = FALSE)
  }
  complete_rows <- NULL
  omitted_rows <- NULL
  if (isTRUE(is_reference_data) && !is.null(reference)) {
    comp_r <- reference$complete_rows
    omit_r <- reference$omitted_rows
    n_fit <- length(comp_r)
    n_orig <- n_fit + length(omit_r)
    if (nrow(X) == n_orig && length(omit_r) > 0L) {
      X <- X[comp_r, , drop = FALSE]
      complete_rows <- comp_r
      omitted_rows <- omit_r
    } else if (nrow(X) == n_fit) {
      complete_rows <- comp_r
      omitted_rows <- omit_r
      if (length(omit_r) > 0L) {
        complete_rows <- seq_len(n_fit)
        omitted_rows <- integer(0L)
      }
    } else {
      stop(arg_name, " row count does not match the observations of the reference.", call. = FALSE)
    }
    ref_rn <- if (inherits(reference, "amd_curve")) {
      rownames(reference$selected_fits[[1L]]$membership)
    } else {
      rownames(reference$membership)
    }
    if (!is.null(ref_rn) && !is.null(rownames(X)) && !identical(as.character(rownames(X)), as.character(ref_rn))) {
      stop(arg_name, " row names do not match the stored reference observations.", call. = FALSE)
    }
  }
  retained <- settings$retained_columns
  rn <- settings$retained_column_names
  ic <- settings$input_column_count
  if (!is.null(rn) &&
      (length(rn) != length(retained) || any(is.na(rn)) ||
       any(!nzchar(rn)) || anyDuplicated(rn) > 0L)) {
    stop("the reference stores empty, missing or duplicate retained variable names; ",
         "variable alignment is ambiguous.", call. = FALSE)
  }
  if (!is.null(colnames(X)) && !is.null(rn)) {
    miss <- setdiff(rn, colnames(X))
    if (length(miss) > 0L) {
      stop(arg_name, " is missing required reference variable(s): ",
           paste(miss, collapse = ", "), ".", call. = FALSE)
    }
    X <- X[, rn, drop = FALSE]
  } else if (!is.null(ic) && ncol(X) == ic) {
    X <- X[, retained, drop = FALSE]
  } else if (ncol(X) == length(retained)) {
    X <- X
  } else {
    stop(arg_name, " columns cannot be aligned with the variables retained by the reference.",
         call. = FALSE)
  }
  storage.mode(X) <- "double"
  if (!isTRUE(is_reference_data)) {
    complete <- stats::complete.cases(X)
    omitted_rows <- which(!complete)
    complete_rows <- which(complete)
    if (length(omitted_rows) > 0L) {
      warning(length(omitted_rows), " row(s) with missing values were omitted before projection.",
              call. = FALSE)
    }
    X <- X[complete, , drop = FALSE]
    if (nrow(X) == 0L) stop(arg_name, " contains no complete rows.", call. = FALSE)
  }
  if (any(!is.finite(X))) stop(arg_name, " contains non-finite values.", call. = FALSE)
  physical <- X
  if (apply_scaling && isTRUE(settings$scaled)) {
    X <- sweep(sweep(X, 2L, settings$scale_center, "-"), 2L, settings$scale_scale, "/")
  }
  list(X = X, physical = physical, complete_rows = complete_rows, omitted_rows = omitted_rows)
}

# Squared Euclidean distances between rows of X and rows of V, accumulated
# coordinate by coordinate (no cancellation, translation invariant).
.amd_sq_dist <- function(X, V) {
  out <- matrix(0.0, nrow = nrow(X), ncol = nrow(V))
  for (k in seq_len(nrow(V))) {
    dk <- sweep(X, 2L, V[k, ], "-")
    out[, k] <- rowSums(dk * dk)
  }
  out
}

# Row-wise maximum absolute value of a matrix.
.amd_row_max_abs <- function(D) {
  A <- abs(D)
  A[cbind(seq_len(nrow(A)), max.col(A, ties.method = "first"))]
}

# Euclidean distances computed with a per-row scale, so that neither underflow
# nor overflow can corrupt them.
.amd_euclid_dist <- function(X, V) {
  out <- matrix(0.0, nrow = nrow(X), ncol = nrow(V))
  for (k in seq_len(nrow(V))) {
    dk <- sweep(X, 2L, V[k, ], "-")
    if (any(!is.finite(dk))) {
      stop("non-finite coordinate differences between observations and prototypes; rescale data.",
           call. = FALSE)
    }
    mx <- .amd_row_max_abs(dk)
    pos <- mx > 0
    if (any(pos)) {
      out[pos, k] <- mx[pos] * sqrt(rowSums((dk[pos, , drop = FALSE] / mx[pos])^2))
    }
  }
  if (any(!is.finite(out))) {
    stop("non-finite Euclidean distances to prototypes; rescale data.", call. = FALSE)
  }
  out
}

# Check numerical compatibility of a matrix supplied as the reference
# observations against the stored fit (values and row order): the stored
# objective, or the stored memberships when no finite objective exists, is
# recomputed at the relative scale of the data.
.amd_verify_reference_data_fit <- function(X, membership, centers, m, objective,
                                           arg_name = "ref_data") {
  msg <- paste0(arg_name, " values or row order do not match the observations ",
                "used to fit the reference.")
  if (ncol(X) != ncol(centers)) stop(msg, call. = FALSE)
  if (is.null(membership) || !is.matrix(membership)) return(invisible(TRUE))
  if (nrow(X) != nrow(membership)) stop(msg, call. = FALSE)
  d_mat <- .amd_euclid_dist(X, centers)
  d_max <- max(d_mat)
  if (!is.finite(d_max) || d_max == 0) return(invisible(TRUE))
  obj_s <- sum((membership ^ as.double(m)) * (d_mat / d_max)^2) / nrow(X)
  if (is.finite(objective)) {
    if (objective > 0 && obj_s > 0) {
      lr <- log(obj_s) + 2 * log(d_max) - log(objective)
      bad <- abs(expm1(lr)) > 1e-5
    } else {
      bad <- !(obj_s <= 1e-12 &&
               (objective <= 0 || (log(objective) - 2 * log(d_max)) < log(1e-12)))
    }
    if (bad) stop(msg, call. = FALSE)
  } else {
    cs <- max(abs(sweep(centers, 2L, colMeans(centers), "-")))
    if (is.finite(cs) && cs > 16 * .Machine$double.eps * max(max(abs(centers)), 1e-300)) {
      U <- .amd_frozen_memberships(X, centers, m)$U
      if (max(abs(U - membership)) > 0.08) stop(msg, call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Fuzzy memberships to frozen centers with weights (d^2)^(-1/(m-1)). A point
# coincides with a center only if every coordinate difference is exactly zero;
# coincident centers share the membership equally. Every (observation, center)
# pair is evaluated on its own scale (log-distance), so distances of very
# different orders of magnitude within one row can neither underflow nor overflow.
.amd_frozen_memberships <- function(X, V, m) {
  n <- nrow(X); K <- nrow(V)
  max_abs <- matrix(0.0, nrow = n, ncol = K)
  dist <- matrix(0.0, nrow = n, ncol = K)
  d2 <- matrix(0.0, nrow = n, ncol = K)
  log_d <- matrix(-Inf, nrow = n, ncol = K)
  for (k in seq_len(K)) {
    dk <- sweep(X, 2L, V[k, ], "-")
    if (any(!is.finite(dk))) {
      stop("non-finite coordinate differences between observations and prototypes; rescale data.",
           call. = FALSE)
    }
    d2[, k] <- rowSums(dk * dk)
    sk <- .amd_row_max_abs(dk)
    max_abs[, k] <- sk
    pos <- sk > 0
    if (any(pos)) {
      uk <- dk[pos, , drop = FALSE] / sk[pos]
      qk <- rowSums(uk * uk)
      dist[pos, k] <- sk[pos] * sqrt(qk)
      log_d[pos, k] <- log(sk[pos]) + 0.5 * log(qk)
    }
  }
  zero <- max_abs == 0
  any_zero <- rowSums(zero) > 0L
  U <- matrix(0.0, nrow = n, ncol = K)
  if (any(any_zero)) {
    z <- zero[any_zero, , drop = FALSE] * 1.0
    U[any_zero, ] <- z / rowSums(z)
  }
  reg <- which(!any_zero)
  if (length(reg) > 0L) {
    logits <- -(2.0 / (m - 1.0)) * log_d[reg, , drop = FALSE]
    mx <- apply(logits, 1L, max)
    e <- exp(logits - mx)
    U[reg, ] <- e / rowSums(e)
  }
  if (any(!is.finite(dist)) || any(!is.finite(U))) {
    stop("non-finite distances or memberships in frozen projection; rescale data.",
         call. = FALSE)
  }
  list(U = U, dist2 = d2, dist = dist)
}

# -- project_configurations ---------------------------------------------------

#' Project new observations onto frozen configurations
#'
#' Assigns fuzzy memberships to observations that were *not* used to fit a set
#' of configurations, using the frozen prototypes and the frozen fuzzifier `m`
#' of the reference analysis. Nothing is refitted and the new sample's own
#' mean or scale are never used: the preprocessing stored in the reference
#' (retained variables, centring and scaling) is applied to `newdata`.
#'
#' Memberships sum to one by construction, so they cannot reveal an observation
#' that lies far from every prototype. `nearest_center_dist` (Euclidean distance
#' to the closest frozen prototype, in the fitted coordinates) and the
#' `out_of_coverage` flag are therefore reported separately. When `ref_data` (the
#' reference observations) is supplied, the coverage threshold is
#' `coverage_mult` times the `coverage_quantile` of the reference distances to
#' their nearest prototype; otherwise a documented heuristic based on the
#' span of the prototypes is used.
#'
#' @param newdata Numeric matrix or data frame with observations in rows.
#' @param reference An `amd_curve` (then `c` is required) or an
#'   `amd_assignment` produced by [assign_configurations()].
#' @param c Integer number of configurations to use (required for an
#'   `amd_curve`; optional check for an `amd_assignment`).
#' @param ref_data Optional reference observations (the data used to build
#'   `reference`, either all input rows or only the complete rows) used to
#'   calibrate the out-of-coverage threshold. Variables are matched by name when
#'   both the data and the reference have names (missing, empty or duplicated
#'   names are errors); rows must match the observations of the fit, with the
#'   original values and order (numerical compatibility with the stored fit
#'   objective and memberships is checked, which can detect incompatible
#'   dimensions and many row permutations, though callers remain responsible for
#'   supplying the exact original matrix and row order).
#' @param coverage_quantile Quantile (default `0.99`) of the reference
#'   nearest-prototype distances.
#' @param coverage_mult Multiplier (default `1.5`) applied to that quantile.
#'
#' @return An object of class `"amd_projection"` with `membership`, `cluster`
#'   (hard assignment in the reference labelling), `max_membership`, `amd`
#'   (mean winning membership minus 1/c), `nearest_center_dist`,
#'   `out_of_coverage`, `coverage_threshold`, `coverage_basis`, `c`, `m`,
#'   `complete_rows` and `omitted_rows`.
#' @seealso [compare_configuration_replication()], [assign_configurations()]
#' @examples
#' set.seed(1)
#' X <- rbind(matrix(rnorm(80, -3), ncol = 2), matrix(rnorm(80, 3), ncol = 2))
#' curve <- compute_amd_curve(X, its = 2, nin = 2, nsp = 3, seeds = 1:4,
#'                            verbose = FALSE)
#' Xnew <- rbind(matrix(rnorm(20, -3), ncol = 2), matrix(rnorm(20, 3), ncol = 2))
#' proj <- project_configurations(Xnew, curve, c = 2, ref_data = X)
#' table(proj$cluster)
#' @export
project_configurations <- function(newdata, reference, c = NULL, ref_data = NULL,
                                   coverage_quantile = 0.99, coverage_mult = 1.5) {
  .amd_project_impl(newdata, reference, c, ref_data, coverage_quantile, coverage_mult)$obj
}

.amd_project_impl <- function(newdata, reference, c, ref_data, coverage_quantile,
                              coverage_mult) {
  ref <- .amd_frozen_reference(reference, c)
  settings <- ref$settings
  m <- as.double(settings$m)
  if (length(m) != 1L || !is.finite(m) || m <= 1) {
    stop("the reference does not store a valid numeric fuzzifier m.", call. = FALSE)
  }
  if (length(coverage_quantile) != 1L || !is.finite(coverage_quantile) ||
      coverage_quantile <= 0 || coverage_quantile >= 1) {
    stop("coverage_quantile must be one number in (0, 1).", call. = FALSE)
  }
  if (length(coverage_mult) != 1L || !is.finite(coverage_mult) || coverage_mult <= 0) {
    stop("coverage_mult must be one positive number.", call. = FALSE)
  }
  al <- .amd_align_to_reference(newdata, settings, arg_name = "newdata")
  V <- ref$centers
  if (ncol(al$X) != ncol(V)) {
    stop("the aligned newdata and the frozen centers have different numbers of variables.",
         call. = FALSE)
  }
  pr <- .amd_frozen_memberships(al$X, V, m)
  U <- pr$U
  rownames(U) <- rownames(al$X)
  colnames(U) <- paste0("config_", seq_len(nrow(V)))
  nearest <- apply(pr$dist, 1L, min)

  ar <- NULL
  if (!is.null(ref_data)) {
    ar <- .amd_align_to_reference(ref_data, settings, reference = reference,
                                  is_reference_data = TRUE, arg_name = "ref_data")
    .amd_verify_reference_data_fit(ar$X, ref$membership, V, m, ref$objective,
                                   arg_name = "ref_data")
    ref_nearest <- apply(.amd_euclid_dist(ar$X, V), 1L, min)
    threshold <- coverage_mult * as.double(stats::quantile(ref_nearest, coverage_quantile, type = 8))
    basis <- "empirical_reference_quantile"
  } else {
    threshold <- coverage_mult * max(.amd_euclid_dist(V, V))
    basis <- "center_span_heuristic"
  }
  if (!is.finite(threshold)) {
    stop("non-finite coverage threshold; rescale data or use a finite coverage_mult.", call. = FALSE)
  }
  out <- list(
    membership = U,
    cluster = max.col(U, ties.method = "first"),
    max_membership = apply(U, 1L, max),
    amd = amd_score(U),
    nearest_center_dist = nearest,
    out_of_coverage = nearest > threshold,
    coverage_threshold = threshold,
    coverage_basis = basis,
    c = ref$c,
    m = m,
    complete_rows = al$complete_rows,
    omitted_rows = al$omitted_rows
  )
  class(out) <- "amd_projection"
  list(obj = out, al = al, ar = ar, ref = ref)
}

#' Print a frozen projection
#' @param x An object of class `"amd_projection"`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.amd_projection <- function(x, ...) {
  cat("Projection onto frozen configurations\n")
  cat(sprintf("  Observations: %d   c = %d   frozen m = %.4f\n",
              nrow(x$membership), x$c, x$m))
  cat("  Hard assignment counts: ",
      paste(sprintf("%d:%d", seq_len(x$c), tabulate(x$cluster, x$c)), collapse = "  "), "\n", sep = "")
  cat(sprintf("  Mean AMD of the projection: %.4f\n", x$amd))
  cat(sprintf("  Out of coverage: %d (threshold %.4g, basis: %s)\n",
              sum(x$out_of_coverage), x$coverage_threshold, x$coverage_basis))
  invisible(x)
}

# -- compare_configuration_replication ---------------------------------------

#' Compare a frozen projection with an independent refit on new data
#'
#' For the same observations `newdata`, compares (i) their projection onto the
#' frozen prototypes and frozen fuzzifier of `reference` with (ii) an independent
#' refit of the same number of configurations. Refit prototypes are matched
#' one-to-one to the reference prototypes in the original coordinates (Hungarian
#' assignment on squared Euclidean distances; no Procrustes rotation). All
#' agreement measures use the *full* set of evaluable observations: rows
#' projected to an unexpected prototype are never excluded, and their frequency
#' is reported when `expected_clusters` is given.
#'
#' When the number of rows is below about 1200 and the bulk dimension exceeds 4,
#' the spectral-adaptive fuzzifier depends on the sample size, so the refit may
#' use a different `m*` than the reference. Both values and both bulk dimensions
#' are returned, together with shifts of the fuzzy prototypes and of the
#' hard-assignment class means, as descriptive context. None of them separates
#' real drift from the dependence of `m*` on the sample size or from sampling
#' variation.
#'
#' @inheritParams project_configurations
#' @param expected_clusters Optional integer vector of reference configurations
#'   expected to occur in `newdata`; used to report the fraction of rows
#'   projected elsewhere.
#' @param its,iter_max Random starts and iteration limit of the independent
#'   refit.
#' @param seeds Optional positive integer seeds (one per start). If `NULL`,
#'   deterministic seeds derived from 2026 are used, so the caller's random
#'   number stream is not advanced.
#'
#' @details
#' Prototype matching minimises the total squared distance between prototypes in
#' the original coordinates; it does not maximise label agreement. The shifts of
#' prototypes and of hard-class means are *descriptive* diagnostics: none of them
#' separates population drift from sampling variation or from the dependence of
#' `m*` on the sample size. `hard_class_mean_shifts_new` compares projection and
#' refit on the same new sample; `hard_class_mean_shifts_vs_ref` compares the
#' projected classes of the new sample with the classes of the reference
#' observations (`ref_data`), and `hard_class_mean_shifts_refit_vs_ref` the refit
#' classes with them.
#'
#' @return An object of class `"amd_replication_comparison"` with `ari`,
#'   `per_cluster_jaccard`, `worst_jaccard`, `n_evaluated`,
#'   `unexpected_projection_count`, `unexpected_projection_fraction`,
#'   `mean_bhattacharyya`, `fcm_center_shifts`, `hard_class_mean_shifts_new`,
#'   `hard_class_mean_shifts_vs_ref`, `hard_class_mean_shifts_refit_vs_ref`,
#'   `fuzzifier_comparison`, `center_matching` and the underlying `projection`
#'   and `refit`.
#' @seealso [project_configurations()]
#' @examples
#' set.seed(2)
#' mk <- function(n) rbind(matrix(rnorm(2 * n, -3), ncol = 2),
#'                         matrix(rnorm(2 * n, 3), ncol = 2))
#' X <- mk(40); Xnew <- mk(30)
#' curve <- compute_amd_curve(X, its = 3, nin = 2, nsp = 3, seeds = 1:6,
#'                            verbose = FALSE)
#' cmp <- compare_configuration_replication(Xnew, curve, c = 2, its = 5, ref_data = X)
#' cmp$ari
#' @export
compare_configuration_replication <- function(newdata, reference, c = NULL,
                                              expected_clusters = NULL, its = 30L,
                                              iter_max = 1000L, seeds = NULL,
                                              ref_data = NULL) {
  its <- as.integer(its)
  if (length(its) != 1L || is.na(its) || its < 1L) stop("its must be one positive integer.", call. = FALSE)
  pi_ <- .amd_project_impl(newdata, reference, c, ref_data, 0.99, 1.5)
  proj <- pi_$obj
  al <- pi_$al
  ar <- pi_$ar
  ref <- pi_$ref
  settings <- ref$settings
  c_use <- ref$c
  if (is.null(seeds)) {
    seeds <- .amd_with_seed(2026L, sample.int(.Machine$integer.max, its))
  }
  m_arg <- if (identical(settings$m_mode, "adaptive")) "adaptive" else as.double(settings$m)
  refit <- assign_configurations(
    al$physical, c = c_use, its = its, iter_max = iter_max, m = m_arg,
    scale_data = isTRUE(settings$scaled), verbose = FALSE, seeds = seeds
  )

  to_physical <- function(V, st) {
    if (isTRUE(st$scaled)) {
      sweep(sweep(V, 2L, st$scale_scale, "*"), 2L, st$scale_center, "+")
    } else {
      V
    }
  }
  V_ref <- to_physical(ref$centers, settings)
  V_new <- to_physical(as.matrix(refit$centers), refit$settings)
  Dc <- .amd_euclid_dist(V_ref, V_new)
  dc_max <- max(Dc)
  if (!is.finite(dc_max)) {
    stop("non-finite prototype distances between reference and refit; rescale data.",
         call. = FALSE)
  }
  cost <- if (dc_max > 0) (Dc / dc_max)^2 else matrix(0.0, c_use, c_use)
  perm <- .amd_v43_hungarian_max(-cost)            # perm[i]: refit center matched to reference i
  inv <- integer(c_use)
  inv[perm] <- seq_len(c_use)
  refit_in_ref <- inv[refit$cluster]
  proj_cluster <- proj$cluster
  n_eval <- length(proj_cluster)

  ari <- .amd_v43_adjusted_rand_score(proj_cluster, refit_in_ref)
  jacc <- vapply(seq_len(c_use), function(i) {
    a <- proj_cluster == i
    b <- refit_in_ref == i
    u <- sum(a | b)
    if (u == 0L) NA_real_ else sum(a & b) / u
  }, numeric(1L))
  names(jacc) <- paste0("config_", seq_len(c_use))
  U_ref_order <- refit$membership[, perm, drop = FALSE]
  bhat <- mean(rowSums(sqrt(proj$membership * U_ref_order)))
  center_shift <- Dc[cbind(seq_len(c_use), perm)]
  names(center_shift) <- names(jacc)

  # c x p matrix of hard-class means (NA rows for empty classes), valid for p = 1.
  class_means <- function(P, labels) {
    out <- matrix(NA_real_, nrow = c_use, ncol = ncol(P))
    for (i in seq_len(c_use)) {
      idx <- labels == i
      if (any(idx)) out[i, ] <- colMeans(P[idx, , drop = FALSE])
    }
    out
  }
  row_norm <- function(M) {
    out <- rep(NA_real_, nrow(M))
    ok <- stats::complete.cases(M)
    if (any(ok)) {
      Mok <- M[ok, , drop = FALSE]
      mx <- .amd_row_max_abs(Mok)
      res <- numeric(nrow(Mok))
      pos <- mx > 0
      if (any(pos)) {
        res[pos] <- mx[pos] * sqrt(rowSums((Mok[pos, , drop = FALSE] / mx[pos])^2))
      }
      out[ok] <- res
    }
    out
  }
  cm_proj <- class_means(al$physical, proj_cluster)
  cm_refit <- class_means(al$physical, refit_in_ref)
  hard_shift_new <- row_norm(cm_proj - cm_refit)
  names(hard_shift_new) <- names(jacc)
  hard_shift_ref <- hard_shift_refit_ref <- NULL
  if (!is.null(ar)) {
    cm_ref <- class_means(ar$physical, ref$cluster)
    hard_shift_ref <- row_norm(cm_proj - cm_ref)
    hard_shift_refit_ref <- row_norm(cm_refit - cm_ref)
    names(hard_shift_ref) <- names(hard_shift_refit_ref) <- names(jacc)
  }
  unexpected_n <- unexpected_f <- NULL
  if (!is.null(expected_clusters)) {
    unexpected_n <- sum(!(proj_cluster %in% as.integer(expected_clusters)))
    unexpected_f <- unexpected_n / n_eval
  }
  spec_ref <- settings$adaptive_spectrum
  spec_new <- refit$settings$adaptive_spectrum
  out <- list(
    ari = ari,
    per_cluster_jaccard = jacc,
    worst_jaccard = if (all(is.na(jacc))) NA_real_ else min(jacc, na.rm = TRUE),
    n_evaluated = n_eval,
    unexpected_projection_count = unexpected_n,
    unexpected_projection_fraction = unexpected_f,
    mean_bhattacharyya = bhat,
    fcm_center_shifts = center_shift,
    hard_class_mean_shifts_new = hard_shift_new,
    hard_class_mean_shifts_vs_ref = hard_shift_ref,
    hard_class_mean_shifts_refit_vs_ref = hard_shift_refit_ref,
    fuzzifier_comparison = list(
      m_star_ref = as.double(settings$m),
      m_star_new = as.double(refit$settings$m),
      d_bulk_ref = if (is.null(spec_ref)) NA_real_ else spec_ref$d_bulk,
      d_bulk_new = if (is.null(spec_new)) NA_real_ else spec_new$d_bulk,
      n_new = n_eval
    ),
    center_matching = list(reference_to_refit = perm,
                           matched_squared_distance = unname(center_shift)^2,
                           matched_distance = unname(center_shift)),
    projection = proj,
    refit = refit
  )
  class(out) <- "amd_replication_comparison"
  out
}

#' Print a replication comparison
#' @param x An object of class `"amd_replication_comparison"`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.amd_replication_comparison <- function(x, ...) {
  cat("Frozen projection versus independent refit\n")
  cat(sprintf("  Evaluated observations: %d\n", x$n_evaluated))
  cat(sprintf("  ARI (full denominator): %.3f   worst Jaccard: %.3f   mean Bhattacharyya: %.3f\n",
              x$ari, x$worst_jaccard, x$mean_bhattacharyya))
  fz <- x$fuzzifier_comparison
  cat(sprintf("  m*: reference %.3f, refit %.3f   D_bulk: reference %.2f, refit %.2f\n",
              fz$m_star_ref, fz$m_star_new, fz$d_bulk_ref, fz$d_bulk_new))
  if (!is.null(x$unexpected_projection_fraction)) {
    cat(sprintf("  Rows projected to unexpected configurations: %d (%.1f%%)\n",
                x$unexpected_projection_count, 100 * x$unexpected_projection_fraction))
  }
  invisible(x)
}

# -- test_paired_persistence_centered ----------------------------------------

#' Centred paired persistence between two visits
#'
#' Quantifies whether individuals keep their position relative to their group
#' between two visits, after removing the displacement shared by the whole
#' group. Within each block (for example family x treatment, or a
#' month x cohort cell), each visit is centred on its own block mean, which
#' removes the common shift `||mean_block(visit 1) - mean_block(visit 2)||^2`
#' exactly. The index
#' `P = 1 - sum ||x1 - x2||^2 / (sum ||x1||^2 + sum ||x2||^2)` (computed on the
#' centred values) equals 0 on average when individuals are exchangeable within
#' their block and is positive when individuals keep their relative position.
#' The p-value is obtained by permuting individuals within blocks (one-sided).
#' Under the null the second visit may be re-paired at random *within each
#' block* (conditional exchangeability of the pairing inside blocks); the null
#' expectation of the index is exactly zero, while the p-value is a Monte Carlo
#' estimate `(1 + #{permuted >= observed}) / (B + 1)` with `B = n_perm`. The index
#' pools blocks in proportion to their dispersion, so blocks with larger
#' within-block spread weigh more. Repeated visits of the same individual,
#' branch or tree do not add independent units: the number of individuals (or of
#' blocks, for block-level conclusions) bounds the evidence.
#'
#' The function never changes the coordinates that are later given to AMD: the
#' centring is internal to this test. Blocks with a single observation carry no
#' within-block information and are excluded (reported).
#'
#' @param X_t1,X_t2 Numeric matrices with the same dimensions: the same
#'   individuals (rows, in the same order) at visits 1 and 2.
#' @param block_id Optional vector (length `nrow(X_t1)`) of blocks; `NULL` uses
#'   a single block.
#' @param n_perm Number of permutations (at least 19, default 999).
#' @param seed Positive integer seed; the caller's random-number stream is
#'   preserved.
#'
#' @return An object of class `"amd_paired_persistence"` with
#'   `persistence_index_centered`, `p_value`, `n_evaluated`,
#'   `n_excluded_singleton_rows`, `n_permutable_blocks`,
#'   `raw_mean_sq_displacement`, `centered_mean_sq_displacement`,
#'   `common_block_shift_mean_sq`, `null_mean_sq_displacement` and
#'   `null_quantiles`.
#' @examples
#' set.seed(3)
#' id <- matrix(rnorm(40 * 3), 40)
#' X1 <- id + matrix(rnorm(120, sd = 0.5), 40)
#' X2 <- id + 2 + matrix(rnorm(120, sd = 0.5), 40)   # common shift, same positions
#' test_paired_persistence_centered(X1, X2, n_perm = 99)
#' @export
test_paired_persistence_centered <- function(X_t1, X_t2, block_id = NULL,
                                             n_perm = 999L, seed = 2026L) {
  .preserve_caller_rng({
    X1 <- as.matrix(X_t1)
    X2 <- as.matrix(X_t2)
    if (!is.numeric(X1) || !is.numeric(X2) || !identical(dim(X1), dim(X2))) {
      stop("X_t1 and X_t2 must be numeric matrices with identical dimensions.", call. = FALSE)
    }
    if (any(!is.finite(X1)) || any(!is.finite(X2))) {
      stop("X_t1 and X_t2 must be finite.", call. = FALSE)
    }
    n <- nrow(X1)
    if (n < 3L || ncol(X1) < 1L) stop("at least 3 individuals and 1 variable are required.", call. = FALSE)
    n_perm <- as.integer(n_perm)
    if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 19L) {
      stop("n_perm must be an integer >= 19.", call. = FALSE)
    }
    if (length(seed) != 1L || !is.finite(seed) || seed < 1 || seed != floor(seed) ||
        seed > .Machine$integer.max) {
      stop("seed must be one positive integer.", call. = FALSE)
    }
    b <- if (is.null(block_id)) rep("all", n) else as.character(block_id)
    if (length(b) != n || anyNA(b)) stop("block_id must have one non-missing entry per row.", call. = FALSE)
    sizes <- table(b)
    use_blocks <- names(sizes)[sizes >= 2L]
    if (length(use_blocks) == 0L) {
      stop("at least one block with two or more individuals is required.", call. = FALSE)
    }
    keep <- b %in% use_blocks
    n_excluded <- sum(!keep)
    X1 <- X1[keep, , drop = FALSE]
    X2 <- X2[keep, , drop = FALSE]
    b <- b[keep]
    blocks <- lapply(use_blocks, function(k) which(b == k))

    X1c <- X1
    X2c <- X2
    shift_sq <- 0.0
    for (idx in blocks) {
      m1 <- colMeans(X1[idx, , drop = FALSE])
      m2 <- colMeans(X2[idx, , drop = FALSE])
      shift_sq <- shift_sq + length(idx) * sum((m1 - m2)^2)
      X1c[idx, ] <- sweep(X1[idx, , drop = FALSE], 2L, m1, "-")
      X2c[idx, ] <- sweep(X2[idx, , drop = FALSE], 2L, m2, "-")
    }
    n_eval <- nrow(X1c)
    s_tot <- sum(X1c^2) + sum(X2c^2)
    d_obs <- sum((X1c - X2c)^2)
    d_raw <- sum((X1 - X2)^2)
    if (!(s_tot > 0)) {
      return(structure(list(
        persistence_index_centered = NA_real_, p_value = NA_real_, n_evaluated = n_eval,
        n_excluded_singleton_rows = n_excluded, n_permutable_blocks = length(blocks),
        note = "no within-block variation in either visit"
      ), class = "amd_paired_persistence"))
    }
    p_obs <- 1.0 - d_obs / s_tot
    p_perm <- .with_preserved_seed(as.integer(seed), {
      vapply(seq_len(n_perm), function(r) {
        cross <- 0.0
        for (idx in blocks) {
          pi_b <- sample.int(length(idx))
          cross <- cross + sum(X1c[idx, , drop = FALSE] * X2c[idx[pi_b], , drop = FALSE])
        }
        2.0 * cross / s_tot
      }, numeric(1L))
    })
    p_value <- (1.0 + sum(p_perm >= p_obs - 1e-12)) / (n_perm + 1.0)
    out <- list(
      persistence_index_centered = p_obs,
      p_value = p_value,
      n_evaluated = n_eval,
      n_excluded_singleton_rows = n_excluded,
      n_permutable_blocks = length(blocks),
      raw_mean_sq_displacement = d_raw / n_eval,
      centered_mean_sq_displacement = d_obs / n_eval,
      common_block_shift_mean_sq = shift_sq / n_eval,
      null_mean_sq_displacement = s_tot / n_eval,
      null_quantiles = stats::quantile(p_perm, c(0.5, 0.95, 0.99), type = 8, names = TRUE),
      n_perm = n_perm
    )
    class(out) <- "amd_paired_persistence"
    out
  })
}

#' Print a centred paired persistence test
#' @param x An object of class `"amd_paired_persistence"`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.amd_paired_persistence <- function(x, ...) {
  cat("Centred paired persistence (within-block permutation test)\n")
  if (is.null(x$raw_mean_sq_displacement)) {
    cat("  Not defined: ", x$note, "\n", sep = "")
    return(invisible(x))
  }
  cat(sprintf("  Individuals evaluated: %d in %d block(s); excluded singletons: %d\n",
              x$n_evaluated, x$n_permutable_blocks, x$n_excluded_singleton_rows))
  cat(sprintf("  Centred persistence index: %.3f   one-sided p = %.4f (%d permutations)\n",
              x$persistence_index_centered, x$p_value, x$n_perm))
  cat(sprintf("  Mean squared displacement: raw %.4g, centred %.4g (common block shift %.4g)\n",
              x$raw_mean_sq_displacement, x$centered_mean_sq_displacement,
              x$common_block_shift_mean_sq))
  invisible(x)
}
