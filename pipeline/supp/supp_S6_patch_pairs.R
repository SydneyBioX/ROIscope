# Per-section correlation between morphology and cell-type concordance of patch pairs across the ILC cohort
# (Supplementary Fig. 6): the ST1 analysis of Fig. 3 applied to every section, for grids of 6, 8 and 10 patches
# a side and a minimum of 10, 20 or 30 spots per patch. Patch definitions follow result3_st1_grid.R.
# Writes results_1_to_5/supp_figures/data/S4_patch_pair_correlations.csv.
source("paths.R")
ROOT <- data_root
SUPP_DATA <- file.path(ROOT, "results_1_to_5", "supp_figures", "data")
dir.create(SUPP_DATA, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(ROOT, "ILC/ilc_data"); RUN <- file.path(ROOT, "github/local_data/roiscope_grid_runs/ilc")
all_best <- read.csv(file.path(RUN, "all_best_single_objectives.csv"), stringsAsFactors = FALSE)
spots_all <- read.csv(file.path(DATA, "bc_spots_um.csv"), stringsAsFactors = FALSE)
morph_all <- read.csv(file.path(DATA, "STutility_spot_metadata.csv"), stringsAsFactors = FALSE)
spots_all$morph_class <- morph_all$morph_class[match(paste(spots_all$sample_id, spots_all$barcode), paste(morph_all$ST, morph_all$raw_barcode))]
sample_ids <- sort(unique(all_best$sample_id))
comp <- function(x, lev) as.numeric(prop.table(table(factor(x, levels = lev))))
jsd0 <- function(p, q) {m <- (p + q) / 2; kl <- function(a, b) {k <- a > 0; sum(a[k] * log(a[k] / b[k]))}; .5 * kl(p, m) + .5 * kl(q, m)}

# patch-pair analysis for one section (as result3_st1_grid.R, without the white-patch filter)
patch_pairs <- function(sid, n, min_spots) {
  s <- spots_all[spots_all$sample_id == sid & !is.na(spots_all$cell_type) & !is.na(spots_all$morph_class), ]
  xe <- seq(min(s$x_um), max(s$x_um), length.out = n + 1); ye <- seq(min(s$y_um), max(s$y_um), length.out = n + 1)
  slot <- (as.integer(cut(s$y_um, ye, include.lowest = TRUE)) - 1L) * n + as.integer(cut(s$x_um, xe, include.lowest = TRUE))
  keep <- which(tabulate(slot, n * n) >= min_spots); if (length(keep) < 5) return(NULL)
  cl <- sort(unique(s$cell_type[slot %in% keep])); ml <- sort(unique(s$morph_class[slot %in% keep]))
  C <- t(sapply(keep, function(k) comp(s$cell_type[slot == k], cl))); M <- t(sapply(keep, function(k) comp(s$morph_class[slot == k], ml)))
  ij <- combn(length(keep), 2)
  data.frame(sample_id = sid, grid = n, min_spots = min_spots,
    morph = apply(ij, 2, function(p) 1 - jsd0(M[p[1], ], M[p[2], ]) / log(2)),
    cell = apply(ij, 2, function(p) 1 - jsd0(C[p[1], ], C[p[2], ]) / log(2)))
}
pp_file <- file.path(SUPP_DATA, "S4_patch_pair_correlations.csv")
if (!file.exists(pp_file)) {
  settings <- expand.grid(grid = c(6, 8, 10), min_spots = c(10, 20, 30))
  res <- do.call(rbind, parallel::mclapply(sample_ids, function(sid) do.call(rbind, lapply(seq_len(nrow(settings)), function(k) {
    z <- patch_pairs(sid, settings$grid[k], settings$min_spots[k]); if (is.null(z)) return(NULL)
    data.frame(sample_id = sid, grid = settings$grid[k], min_spots = settings$min_spots[k], n_pairs = nrow(z),
      r = suppressWarnings(cor(z$morph, z$cell)))})), mc.cores = 4))
  write.csv(res, pp_file, row.names = FALSE)
}
