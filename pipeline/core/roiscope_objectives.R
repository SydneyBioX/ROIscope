norm01 <- function(v) {                         # min-max to [0,1]; flat -> 0.5
  r <- range(v, na.rm = TRUE)
  if (!is.finite(diff(r)) || diff(r) == 0) return(rep(0.5, length(v)))
  (v - r[1]) / diff(r)
}

# D: number of cells or spots
cell_density <- function(in_box) sum(in_box)

# Rmol: closeness to the whole-section composition (negative Jensen-Shannon divergence)
representativeness <- function(props, section_props) {
  p <- pmax(props,     1e-10); p <- p / sum(p)
  q <- pmax(section_props, 1e-10); q <- q / sum(q)
  m <- (p + q) / 2
  jsd <- 0.5 * sum(p * log(p / m)) + 0.5 * sum(q * log(q / m))
  -jsd
}

# Bmol: cell-type balance (Shannon entropy)
celltype_balance <- function(props) {
  p <- props[props > 0]
  -sum(p * log(p))
}

# Imol: pathway information
pathway_information <- function(pw_box) {
  if (is.null(pw_box) || nrow(pw_box) < 2 || ncol(pw_box) < 2) return(NA_real_)
  mat  <- as.matrix(pw_box)
  keep <- apply(mat, 2, var, na.rm = TRUE) > 0        # drop zero-variance pathways
  mat  <- mat[, keep, drop = FALSE]
  if (ncol(mat) < 2) return(NA_real_)
  R <- cor(mat, use = "pairwise.complete.obs")
  if (any(is.na(R)) || any(!is.finite(R))) return(NA_real_)
  diag(R) <- diag(R) + 1e-8
  tryCatch(2 * sum(log(diag(chol(R)))), error = function(e) NA_real_)
}

# Amol: mean activity of one or more chosen pathways
feature_activity <- function(pw_box, feature) {
  if (is.null(pw_box) || nrow(pw_box) < 1) return(NA_real_)
  mean(as.matrix(pw_box[, feature, drop = FALSE]), na.rm = TRUE)
}

# AUCell breaks tied ranks at random, which matters for small gene panels, so the
# rankings are built under a fixed seed (as in the ROIscope package). The grids of
# the paper were scored before this seed was added.
compute_pathway_scores <- function(expr, gene_sets = NULL, ncores = 4, seed = 1) {
  suppressPackageStartupMessages(library(AUCell))
  if (is.null(gene_sets)) {
    gene_set_file <- Sys.getenv(
      "ROISCOPE_GENESET_FILE",
      file.path("core", "Hs_bp_genesets.rds")
    )
    if (!file.exists(gene_set_file))
      stop("Gene-program file not found: ", gene_set_file,
           ". Run from the repository root, supply `gene_sets`, or set ",
           "ROISCOPE_GENESET_FILE.")
    gene_sets <- readRDS(gene_set_file)
  }
  rownames(expr) <- toupper(rownames(expr))
  gs <- lapply(gene_sets, function(g) { g <- toupper(g); g[g %in% rownames(expr)] })
  gs <- gs[vapply(gs, length, integer(1)) > 0]
  if (length(gs) < 2) stop("Fewer than 2 gene sets overlap expr; Imol is undefined.")
  if (!is.null(seed)) set.seed(seed)
  rankings <- AUCell_buildRankings(expr, plotStats = FALSE)
  auc <- AUCell_calcAUC(gs, rankings, nCores = ncores)
  pa  <- getAUC(auc)                            # pathways x cells
  pa[is.nan(pa)] <- 0
  t(pa)                                         # cells x pathways
}

select_best <- function(grid, objective = "D", feature = NULL,
                        selection_rule = c("mean", "euclidean")) {
  selection_rule <- match.arg(selection_rule)
  objs <- unique(objective)
  stopifnot(all(objs %in% c("D", "Rmol", "Bmol", "Imol", "Amol")))
  valid <- Reduce(`&`, lapply(objs, function(o) !is.na(grid[[o]])))
  if (!any(valid))
    stop(sprintf("no ROI has all selected objectives defined (%s)",
                 paste(objs, collapse = "+")))
  scaled <- vapply(objs, function(o) norm01(grid[[o]][valid]),
                   numeric(sum(valid)))
  if (is.null(dim(scaled))) scaled <- matrix(scaled, ncol = 1)
  s <- if (selection_rule == "mean") rowMeans(scaled) else
    -sqrt(rowSums((1 - scaled)^2))
  score <- rep(NA_real_, nrow(grid)); score[valid] <- s

  best <- grid[which.max(score), ]
  lab  <- vapply(objs, function(o)               # label Amol with its pathway name
                 if (o == "Amol" && !is.null(feature))
                   sprintf("Amol(%s)", paste(feature, collapse = ",")) else o,
                 character(1))
  best$objective <- paste(lab, collapse = "+")
  best$score     <- round(max(score, na.rm = TRUE), 4)
  best
}

roiscope_sample <- function(x, y, cell_type, objective = "D", pw = NULL, feature = NULL,
                            box_um = 1000, step_um = 100, min_cells = 30,
                            selection_rule = "mean") {
  combine    <- setdiff(unique(objective), "D")   # non-density objectives to compute
  need_props <- any(c("Rmol", "Bmol") %in% combine)
  if ("Amol" %in% combine) {
    if (is.null(pw) || is.null(feature))
      stop("objective 'Amol' needs `pw` and `feature` (one or more pathway column names in `pw`).")
    if (!all(feature %in% colnames(pw)))
      stop(sprintf("feature(s) not found in pw columns: %s",
                   paste(setdiff(feature, colnames(pw)), collapse = ", ")))
  }
  half   <- box_um / 2
  ct_lev <- sort(unique(cell_type))
  if ("Rmol" %in% combine)
    section_props <- as.numeric(table(factor(cell_type, levels = ct_lev)) / length(cell_type))

  if (min(x) + half > max(x) - half || min(y) + half > max(y) - half) return(NULL)

  x_steps <- seq(min(x) + half, max(x) - half, by = step_um)
  y_steps <- seq(min(y) + half, max(y) - half, by = step_um)
  gx <- rep(x_steps, each = length(y_steps))
  gy <- rep(y_steps, times = length(x_steps))

  n_pos <- length(gx)
  D  <- integer(n_pos)
  Rv <- Bv <- Iv <- Av <- rep(NA_real_, n_pos)

  for (k in seq_len(n_pos)) {
    in_box <- abs(x - gx[k]) <= half & abs(y - gy[k]) <= half
    n <- cell_density(in_box)
    if (n < min_cells) next
    D[k] <- n
    if (need_props)
      props <- as.numeric(table(factor(cell_type[in_box], levels = ct_lev)) / n)
    if ("Rmol" %in% combine) Rv[k] <- representativeness(props, section_props)
    if ("Bmol" %in% combine) Bv[k] <- celltype_balance(props)
    if ("Imol" %in% combine) Iv[k] <- pathway_information(pw[in_box, , drop = FALSE])
    if ("Amol" %in% combine) Av[k] <- feature_activity(pw[in_box, , drop = FALSE], feature)
  }

  grid <- data.frame(X_Coord = gx, Y_Coord = gy, D = D)
  if ("Rmol" %in% combine) grid$Rmol <- Rv
  if ("Bmol" %in% combine) grid$Bmol <- Bv
  if ("Imol" %in% combine) grid$Imol <- Iv
  if ("Amol" %in% combine) grid$Amol <- Av
  grid <- grid[grid$D > 0, ]                       # keep valid boxes (>= min_cells)
  if (nrow(grid) == 0) return(NULL)

  list(grid = grid, best = select_best(grid, objective, feature,
                                     selection_rule = selection_rule))
}
