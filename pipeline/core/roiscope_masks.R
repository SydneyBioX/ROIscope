roiscope_binary_filter <- local({
  compiled <- NULL
  function(x, radius, mode = c("dilate", "erode")) {
    mode <- match.arg(mode)
    if (is.null(compiled)) {
      if (!requireNamespace("Rcpp", quietly = TRUE))
        stop("Rcpp is required for mask construction")
      compiled <<- Rcpp::cppFunction('
Rcpp::LogicalMatrix roiscope_box_filter(Rcpp::LogicalMatrix x,
  int radius, bool dilate) {
  int nx = x.nrow(), ny = x.ncol();
  std::vector<int> prefix((size_t)(nx + 1) * (ny + 1), 0);
  auto at = [&](int i, int j) { return i * (ny + 1) + j; };
  for (int i = 1; i <= nx; ++i)
    for (int j = 1; j <= ny; ++j)
      prefix[at(i,j)] = (x(i-1,j-1) == TRUE) + prefix[at(i-1,j)] +
        prefix[at(i,j-1)] - prefix[at(i-1,j-1)];
  Rcpp::LogicalMatrix result(nx, ny);
  int target = (2 * radius + 1) * (2 * radius + 1);
  for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j) {
    int a = std::max(0, i - radius), b = std::min(nx - 1, i + radius);
    int c = std::max(0, j - radius), d = std::min(ny - 1, j + radius);
    int sum = prefix[at(b+1,d+1)] - prefix[at(a,d+1)] -
      prefix[at(b+1,c)] + prefix[at(a,c)];
    result(i,j) = dilate ? (sum > 0) : (sum == target);
  }
  return result;
}')
    }
    compiled(x, as.integer(radius), mode == "dilate")
  }
})

roiscope_fill_holes <- local({
  compiled <- NULL
  function(x) {
    if (is.null(compiled)) {
      compiled <<- Rcpp::cppFunction('
Rcpp::LogicalMatrix roiscope_fill_internal_holes(Rcpp::LogicalMatrix x) {
  int nx = x.nrow(), ny = x.ncol();
  std::vector<unsigned char> seen((size_t)nx * ny, 0);
  std::vector<int> queue;
  auto push = [&](int i, int j) {
    if (i < 0 || i >= nx || j < 0 || j >= ny) return;
    int k = i + nx * j;
    if (seen[k] || x(i,j) == TRUE) return;
    seen[k] = 1; queue.push_back(k);
  };
  for (int i = 0; i < nx; ++i) { push(i,0); push(i,ny-1); }
  for (int j = 0; j < ny; ++j) { push(0,j); push(nx-1,j); }
  for (size_t h = 0; h < queue.size(); ++h) {
    int k = queue[h], i = k % nx, j = k / nx;
    push(i-1,j); push(i+1,j); push(i,j-1); push(i,j+1);
  }
  Rcpp::LogicalMatrix result(nx,ny);
  for (int i = 0; i < nx; ++i) for (int j = 0; j < ny; ++j)
    result(i,j) = x(i,j) == TRUE || !seen[i + nx * j];
  return result;
}')
    }
    compiled(x)
  }
})

roiscope_finish_mask <- function(tissue, close_um, resolution_um) {
  radius <- as.integer(round(close_um / resolution_um))
  if (radius > 0) {
    tissue <- roiscope_binary_filter(tissue, radius, "dilate")
    tissue <- roiscope_binary_filter(tissue, radius, "erode")
  }
  tissue
}

roiscope_coordinate_mask <- function(x_um, y_um, resolution_um = 20,
                                     close_um = 80, margin_um = 1200) {
  if (length(x_um) != length(y_um) || !length(x_um) ||
      any(!is.finite(x_um)) || any(!is.finite(y_um)))
    stop("Finite paired coordinates are required")
  x0 <- floor((min(x_um) - margin_um) / resolution_um) * resolution_um
  y0 <- floor((min(y_um) - margin_um) / resolution_um) * resolution_um
  nx <- ceiling((max(x_um) + margin_um - x0) / resolution_um)
  ny <- ceiling((max(y_um) + margin_um - y0) / resolution_um)
  ix <- floor((x_um - x0) / resolution_um) + 1L
  iy <- floor((y_um - y0) / resolution_um) + 1L
  counts <- tabulate(ix + nx * (iy - 1L), nbins = nx * ny)
  tissue <- matrix(counts > 0, nx, ny)
  tissue <- roiscope_finish_mask(tissue, close_um, resolution_um)
  list(tissue = tissue, x0_um = x0, y0_um = y0,
    resolution_um = resolution_um,
    source = sprintf("cell_coordinate_proxy_%gum_close_%gum",
      resolution_um, close_um))
}

roiscope_ilc_image_mask <- function(spots, image_file, positions_file,
                                    scalefactors_file, resolution_um = 20,
                                    close_um = 80, margin_um = 1200) {
  if (!requireNamespace("png", quietly = TRUE) ||
      !requireNamespace("jsonlite", quietly = TRUE))
    stop("png and jsonlite are needed for ILC histology masks")
  position <- read.csv(positions_file, header = FALSE)
  names(position)[1:6] <- c("barcode", "in_tissue", "array_row",
    "array_col", "px_row", "px_col")
  matched <- merge(spots[, c("barcode", "x_um", "y_um")],
    position[, c("barcode", "px_row", "px_col")], by = "barcode")
  if (nrow(matched) < 20) stop("Too few matched image/spatial coordinates")
  fit_x <- lm(px_col ~ x_um + y_um, matched)
  fit_y <- lm(px_row ~ x_um + y_um, matched)
  registration_rmse <- max(sqrt(mean(resid(fit_x)^2)),
    sqrt(mean(resid(fit_y)^2)))
  if (registration_rmse > 5)
    stop(sprintf("Image registration RMSE too high: %.1f pixels", registration_rmse))
  scale <- jsonlite::fromJSON(scalefactors_file)$tissue_hires_scalef
  image <- png::readPNG(image_file)
  x0 <- floor((min(spots$x_um) - margin_um) / resolution_um) * resolution_um
  y0 <- floor((min(spots$y_um) - margin_um) / resolution_um) * resolution_um
  nx <- ceiling((max(spots$x_um) + margin_um - x0) / resolution_um)
  ny <- ceiling((max(spots$y_um) + margin_um - y0) / resolution_um)
  xx <- rep(x0 + ((seq_len(nx) - 0.5) * resolution_um), each = ny)
  yy <- rep(y0 + ((seq_len(ny) - 0.5) * resolution_um), nx)
  col <- as.integer(round(scale * (coef(fit_x)[1] + coef(fit_x)[2] * xx +
    coef(fit_x)[3] * yy))) + 1L
  row <- as.integer(round(scale * (coef(fit_y)[1] + coef(fit_y)[2] * xx +
    coef(fit_y)[3] * yy))) + 1L
  inside <- row >= 1 & row <= dim(image)[1] &
    col >= 1 & col <= dim(image)[2]
  tissue <- rep(FALSE, length(xx))
  k <- which(inside)
  if (length(k)) {
    rgb <- cbind(image[cbind(row[k], col[k], 1)],
      image[cbind(row[k], col[k], 2)],
      image[cbind(row[k], col[k], 3)])
    tissue[k] <- apply(rgb, 1, min) < 0.75
  }
  tissue <- matrix(tissue, nx, ny, byrow = TRUE)
  tissue <- roiscope_finish_mask(tissue, close_um, resolution_um)
  list(tissue = tissue, x0_um = x0, y0_um = y0,
    resolution_um = resolution_um,
    source = "registered_histology_outer_silhouette",
    registration_rmse_fullres_px = registration_rmse)
}
