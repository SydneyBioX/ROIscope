#' Select an ROI for a research question
#'
#' Scores all candidate windows on a section with [score_windows()] and
#' returns the window chosen by [select_roi()].
#'
#' @return `roiscope()`: a list with `roi` (one-row data frame) and `windows` (all
#'   candidate windows with their scores).
#' @examples
#' cells <- example_section()
#' fit <- roiscope(cells, "Rmol")
#' fit$roi
#'
#' # several objectives are combined by distance to the ideal point
#' roiscope(cells, c("Rmol", "Bmol"))$roi
#' @export
roiscope <- function(cells, objectives, pathway = NULL, pathways = NULL,
                     morph = NULL, mask = NULL, box_um = 1000, step_um = 100,
                     min_units = 30, weights = NULL) {
  w <- score_windows(cells, pathways = pathways, morph = morph, mask = mask,
                     box_um = box_um, step_um = step_um, min_units = min_units)
  list(roi = select_roi(w, objectives, pathway = pathway, weights = weights),
       windows = w)
}

#' Simulated section for examples and tests
#'
#' A 4 x 3 mm section with three cell types. A tumour-rich region sits on
#' the left and an immune-rich region on the right; the rest is a mixture
#' close to the section average. A dense tumour nest in the lower left holds
#' a fraction `dense` of the cells.
#'
#' @param n Number of cells.
#' @param seed Random seed.
#' @param dense Fraction of cells placed in the dense tumour nest.
#' @return Data frame with `x`, `y` and `cell_type`.
#' @keywords datasets
#' @export
example_section <- function(n = 6000, seed = 1, dense = 0.1) {
  set.seed(seed)
  nd <- round(n * dense)
  x <- c(stats::runif(n - nd, 0, 4000), stats::rnorm(nd, 700, 200))
  y <- c(stats::runif(n - nd, 0, 3000), stats::rnorm(nd, 800, 200))
  keep <- x > 0 & x < 4000 & y > 0 & y < 3000
  x <- x[keep]
  y <- y[keep]
  p_tumour <- ifelse(x < 1200, 0.85, ifelse(x > 2800, 0.15, 0.5))
  p_immune <- ifelse(x > 2800, 0.7, 0.2)
  u <- stats::runif(length(x))
  type <- ifelse(u < p_tumour, "Tumour",
                 ifelse(u < p_tumour + (1 - p_tumour) * p_immune, "Immune",
                        "Stromal"))
  data.frame(x = x, y = y, cell_type = type)
}

#' @details
#' `score_windows()` places square windows of side `box_um` on a grid with spacing `step_um`
#' and scores each on all objectives that the inputs allow:
#'
#' * `D`, number of cells or spots;
#' * `Rmol`, negative Jensen-Shannon divergence between the window's and the
#'   section's cell-type proportions;
#' * `Rmorph`, the same for morphology classes (needs `morph`);
#' * `Bmol`, Shannon entropy of the window's cell-type proportions;
#' * `Imol`, log-determinant of the correlation matrix of pathway activities
#'   across the units in the window (needs `pathways`);
#' * `Amol_<pathway>`, mean activity of each pathway (needs `pathways`).
#'
#' A window is eligible when it holds at least `min_units` units and lies
#' entirely inside the tissue mask. Scores of ineligible windows are `NA`.
#'
#' @param cells Data frame with `x`, `y` (micrometres) and `cell_type`, one
#'   row per cell or spot.
#' @param pathways Optional numeric matrix of pathway activities with one row
#'   per unit in `cells` and named columns, e.g. from [pathway_scores()].
#' @param morph Optional morphology class per unit; `NA` for unannotated units.
#' @param mask Tissue mask from [tissue_mask()] or [visium_mask()]. Built from
#'   the coordinates when `NULL`.
#' @param box_um Window side length.
#' @param step_um Grid spacing.
#' @param min_units Minimum units for a window to be eligible.
#' @return `score_windows()`: a data frame with one row per candidate window: centre (`x`, `y`),
#'   `coverage` (fraction inside the mask), `eligible` and one column per
#'   objective.
#' @rdname roiscope
#' @export
score_windows <- function(cells, pathways = NULL, morph = NULL, mask = NULL,
                          box_um = 1000, step_um = 100, min_units = 30) {
  check_cells(cells)
  if (box_um <= 0 || step_um <= 0) stop("`box_um` and `step_um` must be positive")
  if (is.null(mask)) mask <- tissue_mask(cells$x, cells$y)
  if (is.null(pathways)) {
    pathways <- matrix(numeric(), nrow(cells), 0)
  } else {
    pathways <- as.matrix(pathways)
    storage.mode(pathways) <- "double"
    if (nrow(pathways) != nrow(cells) || any(!is.finite(pathways)))
      stop("`pathways` needs one finite row per row of `cells`")
    if (is.null(colnames(pathways))) stop("`pathways` needs column names")
  }

  half <- box_um / 2
  cx <- seq(min(cells$x) + half, max(cells$x) - half, by = step_um)
  cy <- seq(min(cells$y) + half, max(cells$y) - half, by = step_um)
  if (!length(cx) || !length(cy)) stop("section is smaller than one window")
  x <- rep(cx, each = length(cy))
  y <- rep(cy, times = length(cx))

  types <- factor(cells$cell_type)
  mom <- moments(cells$x, cells$y, types, pathways, cx, cy, half, step_um)
  n <- mom[, 1]
  coverage <- mask_coverage(mask, x, y, box_um)
  eligible <- n >= min_units & coverage >= 1 - 1e-12

  props <- mom[, 1 + seq_len(nlevels(types)), drop = FALSE] / pmax(n, 1)
  out <- data.frame(x = x, y = y, coverage = coverage, eligible = eligible,
                    D = n)
  out$Rmol <- -jsd_rows(props, as.numeric(table(types)) / length(types))
  out$Bmol <- -rowSums(props * log(pmax(props, 1e-10)))

  if (!is.null(morph)) {
    if (length(morph) != nrow(cells)) stop("`morph` must match `cells`")
    keep <- !is.na(morph) & nzchar(morph)
    mt <- factor(morph[keep])
    mm <- moments(cells$x[keep], cells$y[keep], mt,
                  matrix(numeric(), sum(keep), 0), cx, cy, half, step_um)
    mp <- mm[, 1 + seq_len(nlevels(mt)), drop = FALSE] / pmax(mm[, 1], 1)
    out$Rmorph <- -jsd_rows(mp, as.numeric(table(mt)) / length(mt))
    out$Rmorph[mm[, 1] < min_units] <- NA
  }

  p <- ncol(pathways)
  if (p) {
    s0 <- 1 + nlevels(types)
    means <- mom[, s0 + seq_len(p), drop = FALSE] / pmax(n, 1)
    colnames(means) <- paste0("Amol_", colnames(pathways))
    out <- cbind(out, as.data.frame(means))
    out$Imol <- NA_real_
    for (r in which(eligible)) out$Imol[r] <- log_det_cor(mom[r, ], n[r], s0, p)
  }

  score_cols <- setdiff(names(out), c("x", "y", "coverage", "eligible", "D"))
  out[!eligible, score_cols] <- NA
  out
}

# Sums over every window on the grid. Each cell is added to a 2-D difference
# array at the corners of the block of windows that contain it; cumulative
# sums along both axes then give the totals per window.
# Columns: count, one count per group, one sum per pathway, then the upper
# triangle of pathway cross-products.
moments <- function(x, y, groups, pathways, cx, cy, half, step) {
  nx <- length(cx); ny <- length(cy)
  ax <- pmax(0, ceiling((x - half - cx[1]) / step))
  bx <- pmin(nx - 1, floor((x + half - cx[1]) / step))
  ay <- pmax(0, ceiling((y - half - cy[1]) / step))
  by <- pmin(ny - 1, floor((y + half - cy[1]) / step))
  keep <- ax <= bx & ay <= by
  ax <- ax[keep]; bx <- bx[keep]; ay <- ay[keep]; by <- by[keep]
  g <- as.integer(groups)[keep]
  pw <- pathways[keep, , drop = FALSE]
  p <- ncol(pw)

  corner <- function(i, j) i * (ny + 1) + j + 1
  idx <- list(corner(ax, ay), corner(bx + 1, ay), corner(ax, by + 1),
              corner(bx + 1, by + 1))
  sgn <- c(1, -1, -1, 1)
  size <- (nx + 1) * (ny + 1)
  spread <- function(w) {
    d <- matrix(0, size, ncol(w))
    for (k in 1:4) {
      s <- rowsum(w, idx[[k]])
      r <- as.integer(rownames(s))
      d[r, ] <- d[r, ] + sgn[k] * s
    }
    d
  }

  pairs <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  onehot <- outer(g, seq_len(nlevels(groups)), "==") + 0
  d <- spread(cbind(1, onehot, pw))
  if (p) {
    chunks <- split(seq_len(nrow(pairs)), ceiling(seq_len(nrow(pairs)) / 20))
    d <- cbind(d, do.call(cbind, lapply(chunks, function(k)
      spread(pw[, pairs[k, 1], drop = FALSE] * pw[, pairs[k, 2], drop = FALSE]))))
  }

  out <- matrix(0, nx * ny, ncol(d))
  for (f in seq_len(ncol(d))) {
    m <- matrix(d[, f], ny + 1, nx + 1)
    m <- apply(m, 2, cumsum)
    m <- t(apply(m, 1, cumsum))
    out[, f] <- m[seq_len(ny), seq_len(nx)]
  }
  out
}

# Jensen-Shannon divergence (natural log) between each row of p and q.
jsd_rows <- function(p, q) {
  q <- matrix(q, nrow(p), ncol(p), byrow = TRUE)
  m <- (p + q) / 2
  (rowSums(p * log(pmax(p, 1e-10) / pmax(m, 1e-10))) +
     rowSums(q * log(pmax(q, 1e-10) / pmax(m, 1e-10)))) / 2
}

# log det of the within-window pathway correlation matrix, rebuilt from the
# window's sums and cross-products. Pathways with zero variance are dropped.
log_det_cor <- function(m, n, s0, p) {
  mu <- m[s0 + seq_len(p)] / n
  cv <- matrix(0, p, p)
  k <- s0 + p
  for (a in seq_len(p)) for (b in a:p) {
    k <- k + 1
    cv[a, b] <- cv[b, a] <- m[k] / n - mu[a] * mu[b]
  }
  keep <- which(diag(cv) > 1e-12)
  if (length(keep) < 2) return(NA_real_)
  cv <- cv[keep, keep]
  r <- cv / sqrt(outer(diag(cv), diag(cv)))
  diag(r) <- diag(r) + 1e-8
  ch <- tryCatch(chol(r), error = function(e) NULL)
  if (is.null(ch)) NA_real_ else 2 * sum(log(diag(ch)))
}

check_cells <- function(cells) {
  need <- c("x", "y", "cell_type")
  if (!is.data.frame(cells) || !all(need %in% names(cells)))
    stop("`cells` must be a data frame with columns x, y and cell_type")
  if (!nrow(cells) || anyNA(cells[need]))
    stop("`cells` has missing coordinates or cell types")
}

#' @details
#' `select_roi()`: each requested objective is min-max scaled across the eligible windows of
#' the section (a constant objective is set to 0.5). With one objective the
#' highest-scoring window is returned; with several, the window closest to
#' the ideal point (1, ..., 1) in Euclidean distance.
#'
#' @param windows Output of [score_windows()].
#' @param objectives One or more of `"D"`, `"Rmol"`, `"Rmorph"`, `"Bmol"`,
#'   `"Imol"` and `"Amol"`.
#' @param pathway Pathway to maximise when `objectives` includes `"Amol"`.
#' @param weights Optional weights, one per objective, used in the distance.
#' @return `select_roi()`: the selected row of `windows`, with `objective` and
#'   `distance_to_ideal` added.
#' @rdname roiscope
#' @export
select_roi <- function(windows, objectives, pathway = NULL, weights = NULL) {
  cols <- objective_columns(unique(objectives), pathway)
  missing <- setdiff(cols, names(windows))
  if (length(missing))
    stop("not scored: ", paste(missing, collapse = ", "),
         ". Check the inputs given to score_windows().")
  if (is.null(weights)) weights <- rep(1, length(cols))
  if (length(weights) != length(cols)) stop("one weight per objective")

  ok <- windows$eligible & Reduce(`&`, lapply(cols, function(o) is.finite(windows[[o]])))
  if (!any(ok)) stop("no eligible window has all requested scores")
  scaled <- vapply(cols, function(o) rescale01(windows[[o]][ok]), numeric(sum(ok)))
  scaled <- matrix(scaled, ncol = length(cols))
  dist <- sqrt(colSums(weights * t(1 - scaled)^2))

  best <- which(ok)[which.min(dist)]
  roi <- windows[best, , drop = FALSE]
  roi$objective <- paste(cols, collapse = "+")
  roi$distance_to_ideal <- min(dist)
  rownames(roi) <- NULL
  roi
}

objective_columns <- function(objectives, pathway) {
  known <- c("D", "Rmol", "Rmorph", "Bmol", "Imol", "Amol")
  bad <- setdiff(objectives, known)
  if (length(bad)) stop("unknown objective: ", paste(bad, collapse = ", "))
  if ("Amol" %in% objectives) {
    if (length(pathway) != 1) stop("`Amol` needs one `pathway`")
    objectives[objectives == "Amol"] <- paste0("Amol_", pathway)
  }
  objectives
}

rescale01 <- function(v) {
  r <- range(v)
  if (diff(r) == 0) return(rep(0.5, length(v)))
  (v - r[1]) / diff(r)
}

#' Tissue mask from cell or spot coordinates
#'
#' Rasterises the coordinates at `resolution_um` and closes small gaps by
#' dilation followed by erosion. A candidate window is only eligible if it
#' lies entirely inside this mask.
#'
#' @param x,y Coordinates in micrometres.
#' @param resolution_um Pixel size of the mask.
#' @param close_um Radius of the closing step.
#' @param margin_um Empty border added around the tissue.
#' @return A list with a logical matrix `tissue`, its origin (`x0_um`,
#'   `y0_um`), `resolution_um` and a `source` label.
#' @export
tissue_mask <- function(x, y, resolution_um = 20, close_um = 80,
                        margin_um = 1200) {
  if (length(x) != length(y) || !length(x) || !all(is.finite(c(x, y))))
    stop("`x` and `y` must be finite and of equal length")
  x0 <- floor((min(x) - margin_um) / resolution_um) * resolution_um
  y0 <- floor((min(y) - margin_um) / resolution_um) * resolution_um
  nx <- ceiling((max(x) + margin_um - x0) / resolution_um)
  ny <- ceiling((max(y) + margin_um - y0) / resolution_um)
  ix <- floor((x - x0) / resolution_um) + 1L
  iy <- floor((y - y0) / resolution_um) + 1L
  hit <- tabulate(ix + nx * (iy - 1L), nbins = nx * ny) > 0
  tissue <- close_mask(matrix(hit, nx, ny), close_um, resolution_um)
  list(tissue = tissue, x0_um = x0, y0_um = y0, resolution_um = resolution_um,
       source = sprintf("coordinates_%gum_close_%gum", resolution_um, close_um))
}

#' @details
#' `visium_mask()` registers spot coordinates to the high-resolution H&E image with a linear
#' fit and calls a pixel tissue when its darkest RGB channel is below
#' `threshold`.
#'
#' @param spots Data frame with `barcode`, `x_um` and `y_um`.
#' @param image_file Path to `tissue_hires_image.png`.
#' @param positions_file Path to `tissue_positions_list.csv`.
#' @param scalefactors_file Path to `scalefactors_json.json`.
#' @param threshold Intensity below which a pixel counts as tissue.
#' @param max_rmse Largest accepted registration error, in full-resolution pixels.
#' @rdname tissue_mask
#' @export
visium_mask <- function(spots, image_file, positions_file, scalefactors_file,
                        resolution_um = 20, close_um = 80, margin_um = 1200,
                        threshold = 0.75, max_rmse = 5) {
  for (pkg in c("png", "jsonlite"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("visium_mask() needs the '", pkg, "' package")
  pos <- utils::read.csv(positions_file, header = FALSE)
  names(pos)[1:6] <- c("barcode", "in_tissue", "array_row", "array_col",
                       "px_row", "px_col")
  m <- merge(spots[, c("barcode", "x_um", "y_um")],
             pos[, c("barcode", "px_row", "px_col")], by = "barcode")
  if (nrow(m) < 20) stop("too few spots matched to the image")
  fx <- stats::lm(px_col ~ x_um + y_um, m)
  fy <- stats::lm(px_row ~ x_um + y_um, m)
  rmse <- max(sqrt(mean(stats::resid(fx)^2)), sqrt(mean(stats::resid(fy)^2)))
  if (rmse > max_rmse)
    stop(sprintf("image registration error too high (%.1f px)", rmse))

  scale <- jsonlite::fromJSON(scalefactors_file)$tissue_hires_scalef
  img <- png::readPNG(image_file)
  x0 <- floor((min(spots$x_um) - margin_um) / resolution_um) * resolution_um
  y0 <- floor((min(spots$y_um) - margin_um) / resolution_um) * resolution_um
  nx <- ceiling((max(spots$x_um) + margin_um - x0) / resolution_um)
  ny <- ceiling((max(spots$y_um) + margin_um - y0) / resolution_um)
  xx <- rep(x0 + (seq_len(nx) - 0.5) * resolution_um, each = ny)
  yy <- rep(y0 + (seq_len(ny) - 0.5) * resolution_um, nx)
  cf <- stats::coef(fx); rf <- stats::coef(fy)
  col <- as.integer(round(scale * (cf[1] + cf[2] * xx + cf[3] * yy))) + 1L
  row <- as.integer(round(scale * (rf[1] + rf[2] * xx + rf[3] * yy))) + 1L
  ok <- row >= 1 & row <= dim(img)[1] & col >= 1 & col <= dim(img)[2]

  tissue <- logical(length(xx))
  k <- which(ok)
  if (length(k)) {
    rgb <- cbind(img[cbind(row[k], col[k], 1)], img[cbind(row[k], col[k], 2)],
                 img[cbind(row[k], col[k], 3)])
    tissue[k] <- apply(rgb, 1, min) < threshold
  }
  tissue <- close_mask(matrix(tissue, nx, ny, byrow = TRUE), close_um,
                       resolution_um)
  list(tissue = tissue, x0_um = x0, y0_um = y0, resolution_um = resolution_um,
       source = "visium_hires_image", registration_rmse = rmse)
}

close_mask <- function(tissue, close_um, resolution_um) {
  r <- as.integer(round(close_um / resolution_um))
  if (r > 0) tissue <- box_filter(box_filter(tissue, r, TRUE), r, FALSE)
  tissue
}

# Fraction of each window (centres cx, cy) that falls inside the mask.
mask_coverage <- function(mask, cx, cy, box_um) {
  tissue <- mask$tissue
  if (!is.matrix(tissue) || !is.logical(tissue) || anyNA(tissue))
    stop("mask$tissue must be a logical matrix without NA")
  res <- mask$resolution_um
  nx <- nrow(tissue); ny <- ncol(tissue)
  px0 <- floor((cx - box_um / 2 - mask$x0_um) / res) + 1L
  px1 <- ceiling((cx + box_um / 2 - mask$x0_um) / res)
  py0 <- floor((cy - box_um / 2 - mask$y0_um) / res) + 1L
  py1 <- ceiling((cy + box_um / 2 - mask$y0_um) / res)
  inside <- px0 >= 1 & py0 >= 1 & px1 <= nx & py1 <= ny

  cum <- matrix(0, nx + 1L, ny + 1L)
  cum[-1, -1] <- tissue
  cum <- apply(apply(cum, 2, cumsum), 1, cumsum)
  cum <- t(cum)

  out <- numeric(length(cx))
  k <- which(inside)
  if (length(k)) {
    s <- cum[cbind(px1[k] + 1L, py1[k] + 1L)] - cum[cbind(px0[k], py1[k] + 1L)] -
      cum[cbind(px1[k] + 1L, py0[k])] + cum[cbind(px0[k], py0[k])]
    out[k] <- s / ((px1[k] - px0[k] + 1L) * (py1[k] - py0[k] + 1L))
  }
  out
}

# Square dilation (any pixel set) or erosion (all pixels set) of a mask.
box_filter <- function(x, radius, dilate) {
  nx <- nrow(x); ny <- ncol(x)
  cum <- matrix(0, nx + 1, ny + 1)
  cum[-1, -1] <- x
  cum <- t(apply(apply(cum, 2, cumsum), 1, cumsum))
  i <- rep(seq_len(nx), ny); j <- rep(seq_len(ny), each = nx)
  a <- pmax(1, i - radius); b <- pmin(nx, i + radius)
  c <- pmax(1, j - radius); e <- pmin(ny, j + radius)
  s <- cum[cbind(b + 1, e + 1)] - cum[cbind(a, e + 1)] - cum[cbind(b + 1, c)] +
    cum[cbind(a, c)]
  matrix(if (dilate) s > 0 else s == (2 * radius + 1)^2, nx, ny)
}

#' @details
#' `gene_programs()` returns the sixteen human gene programs used in the
#' paper, curated by hand: fifteen from Gene Ontology biological processes and
#' one (`cci_potential`) from CellChat ligands, receptors and cofactors.
#'
#' @return `gene_programs()`: a named list of character vectors of gene symbols.
#' @rdname pathway_scores
#' @export
gene_programs <- function() {
  gene_sets
}

#' Pathway activity per cell or spot
#'
#' Scores each gene program in every unit with AUCell. Programs with no genes
#' in `expr` are dropped. AUCell breaks tied ranks at random, which matters
#' for small gene panels, so a seed is set for reproducible scores.
#'
#' @param expr Genes x units expression matrix (counts or normalised).
#' @param programs Named list of gene sets; defaults to [gene_programs()].
#' @param cores Number of cores passed to AUCell.
#' @param seed Random seed for AUCell's tie-breaking; `NULL` leaves the RNG alone.
#' @return `pathway_scores()`: units x programs matrix of AUC scores.
#' @export
pathway_scores <- function(expr, programs = gene_programs(), cores = 1,
                           seed = 1) {
  if (!requireNamespace("AUCell", quietly = TRUE))
    stop("pathway_scores() needs the Bioconductor package 'AUCell'")
  rownames(expr) <- toupper(rownames(expr))
  programs <- lapply(programs, function(g) intersect(toupper(g), rownames(expr)))
  programs <- programs[lengths(programs) > 0]
  if (length(programs) < 2) stop("fewer than two programs overlap `expr`")
  if (!is.null(seed)) set.seed(seed)
  rank <- AUCell::AUCell_buildRankings(expr, plotStats = FALSE, verbose = FALSE)
  auc <- AUCell::getAUC(AUCell::AUCell_calcAUC(programs, rank, nCores = cores,
                                               verbose = FALSE))
  auc[is.nan(auc)] <- 0
  t(auc)
}
