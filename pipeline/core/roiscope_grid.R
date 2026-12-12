if (!exists("celltype_balance", mode = "function"))
  source("core/roiscope_objectives.R")

roiscope_fast_moments <- local({
  compiled <- NULL
  function(x, y, group, pathways, cx, cy, half_um, step_um) {
    if (is.null(compiled)) {
      if (!requireNamespace("Rcpp", quietly = TRUE))
        stop("Rcpp is required for the fast grid scorer")
      compiled <<- Rcpp::cppFunction('
Rcpp::NumericMatrix roiscope_rectangle_moments(Rcpp::NumericVector x,
  Rcpp::NumericVector y, Rcpp::IntegerVector group,
  Rcpp::NumericMatrix path, int ngroups, double cx0, double cy0,
  int nx, int ny, double step, double half) {
  int n = x.size(), p = path.ncol(), nf = 1 + ngroups + p + p * (p + 1) / 2;
  int stride = (nx + 1) * (ny + 1);
  std::vector<double> d((size_t)nf * stride, 0.0);
  auto add = [&](int f, int ax, int ay, int bx, int by, double v) {
    size_t s = (size_t)f * stride;
    d[s + ax * (ny + 1) + ay] += v;
    d[s + (bx + 1) * (ny + 1) + ay] -= v;
    d[s + ax * (ny + 1) + by + 1] -= v;
    d[s + (bx + 1) * (ny + 1) + by + 1] += v;
  };
  for (int i = 0; i < n; ++i) {
    int ax = std::max(0, (int)std::ceil((x[i] - half - cx0) / step));
    int bx = std::min(nx - 1, (int)std::floor((x[i] + half - cx0) / step));
    int ay = std::max(0, (int)std::ceil((y[i] - half - cy0) / step));
    int by = std::min(ny - 1, (int)std::floor((y[i] + half - cy0) / step));
    if (ax > bx || ay > by) continue;
    add(0, ax, ay, bx, by, 1.0);
    if (group[i] >= 0) add(1 + group[i], ax, ay, bx, by, 1.0);
    for (int a = 0; a < p; ++a)
      add(1 + ngroups + a, ax, ay, bx, by, path(i, a));
    int f = 1 + ngroups + p;
    for (int a = 0; a < p; ++a)
      for (int b = a; b < p; ++b)
        add(f++, ax, ay, bx, by, path(i, a) * path(i, b));
  }
  Rcpp::NumericMatrix result(nx * ny, nf);
  for (int f = 0; f < nf; ++f) {
    size_t s = (size_t)f * stride;
    for (int ix = 0; ix <= nx; ++ix)
      for (int iy = 1; iy <= ny; ++iy)
        d[s + ix * (ny + 1) + iy] += d[s + ix * (ny + 1) + iy - 1];
    for (int ix = 1; ix <= nx; ++ix)
      for (int iy = 0; iy <= ny; ++iy)
        d[s + ix * (ny + 1) + iy] += d[s + (ix - 1) * (ny + 1) + iy];
    for (int ix = 0; ix < nx; ++ix)
      for (int iy = 0; iy < ny; ++iy)
        result(ix * ny + iy, f) = d[s + ix * (ny + 1) + iy];
  }
  return result;
}')
    }
    compiled(x, y, as.integer(group), pathways, max(group) + 1L,
      cx[1], cy[1], length(cx), length(cy), step_um, half_um)
  }
})

roiscope_mask_coverage <- function(mask, cx, cy, box_um) {
  if (is.null(mask)) stop("A registered tissue mask is required")
  tissue <- mask$tissue
  if (!is.matrix(tissue) || !is.logical(tissue) || anyNA(tissue))
    stop("mask$tissue must be a logical matrix without missing pixels")
  resolution <- mask$resolution_um
  if (length(resolution) != 1 || !is.finite(resolution) || resolution <= 0)
    stop("mask$resolution_um must be a positive scalar")
  nx <- nrow(tissue); ny <- ncol(tissue)
  px0 <- floor((cx - box_um / 2 - mask$x0_um) / resolution) + 1L
  px1 <- ceiling((cx + box_um / 2 - mask$x0_um) / resolution)
  py0 <- floor((cy - box_um / 2 - mask$y0_um) / resolution) + 1L
  py1 <- ceiling((cy + box_um / 2 - mask$y0_um) / resolution)
  within <- px0 >= 1 & py0 >= 1 & px1 <= nx & py1 <= ny
  integral <- matrix(0, nx + 1L, ny + 1L)
  integral[-1, -1] <- tissue
  for (j in seq_len(ny + 1L)) integral[, j] <- cumsum(integral[, j])
  for (i in seq_len(nx + 1L)) integral[i, ] <- cumsum(integral[i, ])
  result <- rep(0, length(cx))
  k <- which(within)
  if (length(k)) {
    index <- function(a, b) integral[cbind(a, b)]
    total <- index(px1[k] + 1L, py1[k] + 1L) -
      index(px0[k], py1[k] + 1L) -
      index(px1[k] + 1L, py0[k]) + index(px0[k], py0[k])
    result[k] <- total / ((px1[k] - px0[k] + 1L) *
      (py1[k] - py0[k] + 1L))
  }
  result
}

roiscope_score_grid <- function(cells, pathway_scores = NULL,
                                morph_type = NULL, mask,
                                box_um = 1000, step_um = 100,
                                min_units = 30, min_coverage = 1) {
  stopifnot(all(c("x_um", "y_um", "cell_type") %in% names(cells)))
  if (nrow(cells) < 1 || anyNA(cells$x_um) || anyNA(cells$y_um) ||
      anyNA(cells$cell_type)) stop("Missing spatial coordinates or cell types")
  if (!is.finite(box_um) || box_um <= 0 || !is.finite(step_um) || step_um <= 0)
    stop("box_um and step_um must be positive")
  if (!is.null(pathway_scores)) {
    pathway_scores <- as.matrix(pathway_scores)
    if (nrow(pathway_scores) != nrow(cells) || any(!is.finite(pathway_scores)))
      stop("pathway_scores must have one finite row per spatial unit")
    if (is.null(colnames(pathway_scores)))
      stop("pathway_scores needs pathway column names")
    storage.mode(pathway_scores) <- "double"
  } else pathway_scores <- matrix(numeric(), nrow(cells), 0)
  if (is.null(morph_type)) morph_type <- rep(NA_character_, nrow(cells))
  if (length(morph_type) != nrow(cells)) stop("morph_type length mismatch")
  half <- box_um / 2
  cx <- seq(min(cells$x_um) + half, max(cells$x_um) - half, by = step_um)
  cy <- seq(min(cells$y_um) + half, max(cells$y_um) - half, by = step_um)
  if (!length(cx) || !length(cy)) stop("Sample is smaller than the ROI")
  x <- rep(cx, each = length(cy)); y <- rep(cy, length(cx))
  coverage <- roiscope_mask_coverage(mask, x, y, box_um)
  groups <- factor(cells$cell_type)
  mom <- roiscope_fast_moments(cells$x_um, cells$y_um,
    as.integer(groups) - 1L, pathway_scores, cx, cy, half, step_um)
  n <- mom[, 1]
  eligible <- n >= min_units & coverage >= min_coverage - 1e-12
  grid <- data.frame(X_Coord = x, Y_Coord = y,
    box_um = box_um, step_um = step_um,
    tissue_coverage = coverage, D = n, eligible = eligible,
    mask_source = mask$source)
  props <- mom[, 1 + seq_len(nlevels(groups)), drop = FALSE] / pmax(n, 1)
  whole <- as.numeric(table(groups)) / length(groups)
  q <- matrix(whole, nrow(props), ncol(props), byrow = TRUE)
  mid <- (props + q) / 2
  grid$Bmol <- -rowSums(props * log(pmax(props, 1e-10)))
  grid$Rmol <- -(rowSums(props * log(pmax(props, 1e-10) / pmax(mid, 1e-10))) +
    rowSums(q * log(q / pmax(mid, 1e-10)))) / 2
  grid$Bmol[!eligible] <- NA_real_; grid$Rmol[!eligible] <- NA_real_
  morph_keep <- !is.na(morph_type) & nzchar(morph_type)
  if (any(morph_keep)) {
    mg <- factor(morph_type[morph_keep])
    mm <- roiscope_fast_moments(cells$x_um[morph_keep],
      cells$y_um[morph_keep], as.integer(mg) - 1L,
      matrix(numeric(), sum(morph_keep), 0), cx, cy, half, step_um)
    mn <- mm[, 1]
    mp <- mm[, 1 + seq_len(nlevels(mg)), drop = FALSE] / pmax(mn, 1)
    mq <- matrix(as.numeric(table(mg)) / length(mg), nrow(mp), ncol(mp),
      byrow = TRUE)
    m2 <- (mp + mq) / 2
    grid$Rmorph <- -(rowSums(mp * log(pmax(mp, 1e-10) /
      pmax(m2, 1e-10))) + rowSums(mq * log(mq / pmax(m2, 1e-10)))) / 2
    grid$Rmorph[!eligible | mn < min_units] <- NA_real_
  }
  p <- ncol(pathway_scores)
  if (p) {
    sum_start <- 1 + nlevels(groups)
    for (j in seq_len(p)) {
      name <- paste0("Amol_", colnames(pathway_scores)[j])
      grid[[name]] <- mom[, sum_start + j] / pmax(n, 1)
      grid[[name]][!eligible] <- NA_real_
    }
    grid$Imol <- NA_real_
    cross_start <- sum_start + p
    for (r in which(eligible)) {
      means <- mom[r, sum_start + seq_len(p)] / n[r]
      covar <- matrix(0, p, p)
      j <- 0L
      for (a in seq_len(p)) for (b in a:p) {
        j <- j + 1L
        covar[a, b] <- mom[r, cross_start + j] / n[r] - means[a] * means[b]
        covar[b, a] <- covar[a, b]
      }
      keep <- which(diag(covar) > 1e-12)
      if (length(keep) < 2) next
      R <- covar[keep, keep, drop = FALSE]
      R <- R / sqrt(outer(diag(R), diag(R)))
      diag(R) <- diag(R) + 1e-8
      ch <- tryCatch(chol(R), error = function(e) NULL)
      if (!is.null(ch)) grid$Imol[r] <- 2 * sum(log(diag(ch)))
    }
  }
  grid
}

roiscope_select_from_grid <- function(grid, objectives,
                                       method = c("euclidean", "mean")) {
  method <- match.arg(method)
  objectives <- unique(objectives)
  if (!length(objectives) || !all(objectives %in% names(grid)))
    stop("Unknown objective; choose columns present in the saved grid")
  valid <- grid$eligible & Reduce(`&`, lapply(objectives,
    function(o) is.finite(grid[[o]])))
  if (!any(valid)) stop("No tissue-covered candidate has all requested scores")
  scaled <- vapply(objectives,
    function(o) norm01(grid[[o]][valid]), numeric(sum(valid)))
  if (is.null(dim(scaled))) scaled <- matrix(scaled, ncol = 1)
  distance <- sqrt(rowSums((1 - scaled)^2))
  combined <- if (method == "euclidean") -distance else rowMeans(scaled)
  chosen <- which(valid)[which.max(combined)]
  best <- grid[chosen, , drop = FALSE]
  best$objective <- paste(objectives, collapse = "+")
  best$selection_rule <- method
  best$combined_score <- combined[which.max(combined)]
  best$distance_to_ideal <- distance[which.max(combined)]
  best
}
