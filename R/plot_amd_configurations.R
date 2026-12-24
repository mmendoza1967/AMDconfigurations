# Combined three-panel configuration display (AMDconfigurations 0.6.0).

.amd_top_right_singular <- function(R) {
  # First right singular vector of R (n x d); Gram trick when d > n. The matrix
  # is rescaled first, so the result does not depend on the units of R.
  if (nrow(R) == 0L) return(NULL)
  ms <- max(abs(R))
  if (!is.finite(ms) || ms <= 0) return(NULL)
  R <- R / ms
  if (ncol(R) > nrow(R)) {
    e <- eigen(tcrossprod(R), symmetric = TRUE)
    v <- as.double(crossprod(R, e$vectors[, 1L]))
  } else {
    v <- svd(R, nu = 0L, nv = 1L)$v[, 1L]
  }
  nv <- sqrt(sum(v * v))
  if (!is.finite(nv) || nv <= 0) return(NULL)
  v / nv
}

.amd_orient_axis <- function(v) {
  if (v[which.max(abs(v))] < 0) -v else v
}

#' Plot configurations together with the AMD curve
#'
#' Draws, side by side and always together, three synchronised views of the
#' configurations of one resolution `c`:
#' \enumerate{
#'   \item the AMD curve with the chosen `c` marked (and the fuzzifier used);
#'   \item the *Euclidean plane of the prototypes*: observations and prototypes
#'     projected on the two axes that best separate the prototypes, which keeps
#'     differences of level ("low / medium / high"); the percentage of the
#'     between-prototype separation captured by the plane is printed;
#'   \item the *disc of directions*: each observation is reduced to its
#'     direction from a reference centre (its length is discarded) and projected
#'     on the same plane, with a ray towards the direction of every prototype;
#'     the mean fraction of each direction that fits in the plane (`r^2`) is
#'     printed so that the reader knows how much is out of view.
#' }
#'
#' @section How to read the panels:
#' The ordinary plane is like a map: distances and levels are kept. The disc is
#' like a compass: it ignores how large each value is and shows *where the
#' response points*. Groups that differ in direction are cleanly separated on
#' the disc; groups that differ mainly in magnitude (the same pattern at a
#' higher or lower level) overlap there. That is why the three panels are
#' always drawn together and the disc is never offered alone.
#'
#' The plane is always built around the barycentre of the prototypes. For
#' `c >= 3` it is spanned by the first two singular axes of the prototypes
#' centred on that barycentre (for `c = 3` it holds 100 percent of their
#' separation, also when the rows are unit vectors); for `c = 2` it is spanned
#' by the axis joining the two prototypes and the first principal direction of
#' the data orthogonal to it. The *reference centre of the directions* is the
#' origin when every row is already a unit vector and the barycentre of the
#' prototypes otherwise. The plane and the mean captured fraction `r^2` are
#' computed from all observations; `max_points` only limits how many points are
#' drawn. If all prototypes coincide the separation percentage is undefined
#' (`NA`).
#'
#' @param amd_object A current `amd_curve` from [compute_amd_curve()].
#' @param data The data matrix used to build `amd_object` (all input rows, or
#'   only the complete rows), with the same variables. Numerical compatibility
#'   with the stored fit is checked; supply the original matrix in its original
#'   row order.
#' @param c The explicit number of configurations to display.
#' @param main Optional overall title.
#' @param palette Optional vector of `c` colours.
#' @param point_cex Point size.
#' @param max_points Maximum number of observations drawn (a deterministic
#'   subsample is used above it; the plane and `r^2` still use all rows).
#' @param open_device Logical; open a new device first.
#' @param ... Currently unused; accepted so that graphical arguments passed through
#'   [plot_AMD()] or `plot()` do not cause an error.
#'
#' @return Invisibly, a list with the geometry used (`c`, `m`,
#'   `reference_center`, `plane_center`, `basis`, `points_2d`, `prototypes_2d`, `directions_2d`,
#'   `prototype_directions_2d`, `cluster`, `between_prototype_energy_pct`,
#'   `mean_direction_r2`).
#' @seealso [plot_AMD()], [assign_configurations()]
#' @examples
#' set.seed(4)
#' X <- rbind(matrix(rnorm(90, 0, .6), ncol = 3), matrix(rnorm(90, 4, .6), ncol = 3),
#'            matrix(rnorm(90, 8, .6), ncol = 3))
#' curve <- compute_amd_curve(X, its = 2, nin = 2, nsp = 4, seeds = 1:6, verbose = FALSE)
#' geo <- plot_amd_configurations(curve, X, c = 3)
#' geo$between_prototype_energy_pct
#' @export
plot_amd_configurations <- function(amd_object, data, c, main = NULL, palette = NULL,
                                    point_cex = 0.75, max_points = 5000L,
                                    open_device = FALSE, ...) {
  if (!inherits(amd_object, "amd_curve") || .amd_curve_schema(amd_object) != "current" ||
      is.null(amd_object$selected_fits)) {
    stop("amd_object must be a current amd_curve with selected_fits.", call. = FALSE)
  }
  if (length(c) != 1L || !is.finite(c) || c < 2 || c != floor(c)) {
    stop("c must be one explicit integer >= 2.", call. = FALSE)
  }
  key <- as.character(as.integer(c))
  if (!key %in% names(amd_object$selected_fits)) {
    stop("c = ", c, " was not evaluated in the supplied AMD curve.", call. = FALSE)
  }
  if (length(open_device) != 1L || is.na(open_device) || !is.logical(open_device)) {
    stop("open_device must be TRUE or FALSE.", call. = FALSE)
  }
  settings <- amd_object$settings
  fit <- amd_object$selected_fits[[key]]
  V <- as.matrix(fit$centers)
  cc <- as.integer(c)

  al <- .amd_align_to_reference(data, settings, apply_scaling = TRUE,
                                reference = amd_object, is_reference_data = TRUE,
                                arg_name = "data")
  X <- al$X
  if (ncol(X) != ncol(V) || nrow(X) != nrow(fit$membership)) {
    stop("data is inconsistent with the stored fit.", call. = FALSE)
  }
  if (ncol(X) < 2L) stop("at least two variables are required for a plane.", call. = FALSE)
  .amd_verify_reference_data_fit(X, fit$membership, V, settings$m, fit$objective,
                                 arg_name = "data")
  cluster <- fit$cluster

  # Prototype plane: built on the prototype barycentre and on all observations
  # (never on the drawing subsample), so that its quality does not depend on
  # max_points. All thresholds are relative to the scale of the data.
  bar_v <- colMeans(V)
  W <- sweep(V, 2L, bar_v, "-")
  Xp <- sweep(X, 2L, bar_v, "-")
  ref_scale <- max(max(abs(X)), max(abs(V)))
  w_scale <- max(abs(W))
  coincident <- !is.finite(w_scale) || w_scale == 0 ||
    w_scale <= 16 * .Machine$double.eps * ref_scale
  Ws <- if (coincident) W else W / w_scale
  e1 <- NULL
  e2 <- NULL
  if (coincident) {
    e1 <- .amd_top_right_singular(Xp)
    if (is.null(e1)) e1 <- c(1, rep(0, ncol(X) - 1L))
  } else if (cc >= 3L) {
    sv <- svd(Ws, nu = 0L, nv = 2L)
    e1 <- sv$v[, 1L]
    if (length(sv$d) >= 2L && sv$d[[2L]] > 1e-10 * max(sv$d[[1L]], 1e-300)) e2 <- sv$v[, 2L]
  } else {
    ax <- Ws[2L, ] - Ws[1L, ]
    e1 <- ax / sqrt(sum(ax * ax))
  }
  if (is.null(e2)) {
    R_all <- Xp - (Xp %*% e1) %*% t(e1)
    e2 <- .amd_top_right_singular(R_all)
  }
  if (!is.null(e2)) {
    e2 <- e2 - sum(e2 * e1) * e1
    n2 <- sqrt(sum(e2 * e2))
    e2 <- if (is.finite(n2) && n2 > 1e-12) e2 / n2 else NULL
  }
  if (is.null(e2)) {
    # Degenerate residual: complete the basis with the coordinate axis least
    # aligned with the first axis.
    u <- numeric(length(e1))
    u[[which.min(abs(e1))]] <- 1
    e2 <- u - sum(u * e1) * e1
    e2 <- e2 / sqrt(sum(e2 * e2))
  }
  E <- cbind(.amd_orient_axis(e1), .amd_orient_axis(e2))
  energy_pct <- if (coincident) NA_real_ else 100 * sum((Ws %*% E)^2) / sum(Ws * Ws)

  # Directions: reference centre is the origin for unit rows, the prototype
  # barycentre otherwise. The mean captured fraction uses every observation.
  norms <- .amd_euclid_dist(X, matrix(0, 1L, ncol(X)))[, 1L]
  mu0 <- if (all(abs(norms - 1) < 1e-6)) rep(0, ncol(X)) else bar_v
  Xd <- sweep(X, 2L, mu0, "-")
  Vd_c <- sweep(V, 2L, mu0, "-")
  unit_rows <- function(M) {
    mx <- .amd_row_max_abs(M)
    ok <- (mx > 0) & (mx > 16 * .Machine$double.eps * max(ref_scale, max(mx)))
    out <- matrix(0, nrow(M), ncol(M))
    if (any(ok)) {
      Mo <- M[ok, , drop = FALSE] / mx[ok]
      out[ok, ] <- Mo / sqrt(rowSums(Mo * Mo))
    }
    list(U = out, ok = ok)
  }
  ux <- unit_rows(Xd)
  nz <- ux$ok
  D2_all <- ux$U %*% E
  r2 <- if (any(nz)) mean(rowSums(D2_all[nz, , drop = FALSE]^2)) else NA_real_
  Vd2 <- unit_rows(Vd_c)$U %*% E
  V2 <- W %*% E

  max_points <- as.integer(max_points)
  sel <- seq_len(nrow(X))
  if (nrow(X) > max_points) {
    sel <- sort(.amd_with_seed(2026L, sample.int(nrow(X), max_points)))
  }
  P2 <- (Xp[sel, , drop = FALSE]) %*% E
  D2 <- D2_all[sel, , drop = FALSE]

  cols <- if (is.null(palette)) grDevices::hcl.colors(cc, "Dark 3") else rep_len(palette, cc)
  pt_col <- cols[cluster[sel]]

  if (open_device) grDevices::dev.new()
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(mfrow = c(1L, 3L), mar = c(4.2, 4.2, 3.2, 1),
                oma = if (is.null(main)) c(0, 0, 0, 0) else c(0, 0, 2, 0))

  ks <- .amd_curve_candidates(amd_object$curve)
  graphics::plot(ks, amd_object$curve, type = "b", pch = 16,
                 xlab = "Number of configurations (c)", ylab = "AMD",
                 main = sprintf("AMD curve (m = %.3f)", as.double(settings$m)))
  graphics::abline(v = cc, col = "#D7301F", lty = 2, lwd = 2)
  graphics::points(cc, amd_object$curve[[key]], pch = 21, bg = "#D7301F", cex = 1.6)

  graphics::plot(P2[, 1L], P2[, 2L], col = pt_col, pch = 16, cex = point_cex,
                 xlab = "plane axis 1", ylab = "plane axis 2", asp = 1,
                 main = "Prototype plane (levels kept)")
  graphics::points(V2[, 1L], V2[, 2L], pch = 21, bg = cols, cex = 2.4, lwd = 2)
  graphics::text(V2[, 1L], V2[, 2L], labels = seq_len(cc), cex = 0.8)
  graphics::mtext(
    if (is.na(energy_pct)) "between-prototype separation: undefined (coincident prototypes)"
    else sprintf("between-prototype separation in plane: %.1f%%", energy_pct),
    side = 1L, line = 3, cex = 0.75)

  th <- seq(0, 2 * pi, length.out = 361L)
  graphics::plot(cos(th), sin(th), type = "l", col = "grey50", asp = 1,
                 xlim = c(-1.15, 1.15), ylim = c(-1.15, 1.15),
                 xlab = "direction axis 1", ylab = "direction axis 2",
                 main = "Disc of directions (compass)")
  graphics::points(D2[, 1L], D2[, 2L], col = pt_col, pch = 16, cex = point_cex)
  graphics::segments(0, 0, Vd2[, 1L], Vd2[, 2L], col = cols, lwd = 3)
  graphics::text(1.1 * Vd2[, 1L], 1.1 * Vd2[, 2L], labels = seq_len(cc), cex = 0.8)
  graphics::mtext(sprintf("direction captured in plane (mean r^2): %.2f", r2),
                  side = 1L, line = 3, cex = 0.75)
  if (!is.null(main)) graphics::mtext(main, outer = TRUE, line = 0, font = 2)

  invisible(list(
    c = cc, m = as.double(settings$m), reference_center = mu0, plane_center = bar_v,
    basis = E, points_2d = P2, prototypes_2d = V2, directions_2d = D2,
    prototype_directions_2d = Vd2, cluster = cluster[sel], rows_drawn = sel,
    between_prototype_energy_pct = energy_pct, mean_direction_r2 = r2
  ))
}
