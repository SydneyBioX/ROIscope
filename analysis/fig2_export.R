# Write the figure-ready data for Fig. 2 (one file per panel).
# Runs the data-preparation part of ../pipeline/result2/result2.R (everything
# before the figure is assembled), so the values are the ones the published
# panels were drawn from.

dir.create("../data/fig2", recursive = TRUE, showWarnings = FALSE)
out <- normalizePath("../data/fig2")
src <- readLines("../pipeline/result2/result2.R")
stop_at <- grep("^# cells or spots per ROI", src) - 1
owd <- setwd("../pipeline")   # result2.R sources its helpers relative to pipeline/
eval(parse(text = src[seq_len(stop_at)]), envir = globalenv())
setwd(owd)

method_name <- c(Rmol = "Rmol", S2omics = "S2omics", Random = "Random", whole_section = "Whole section")
# Rows are written in the order of the published source data: within a section
# or gene, Random, S2omics, Rmol (the dots in d-f are jittered by row).
row_order <- c("Random", "S2omics", "Rmol")
save <- function(d, name) {
  f <- file.path(out, name)
  if (grepl("\\.gz$", f)) { con <- gzfile(f, "w"); write.csv(d, con, row.names = FALSE); close(con) }
  else write.csv(d, f, row.names = FALSE)
}

# a: example section S1_Top, its cells and the three ROIs
save(data.frame(x = s1_cells$x, y = s1_cells$y, cell_type = s1_cells$type), "fig2a_cells.csv.gz")
xr <- xenium_roi_table()
xr <- xr[xr$sample_id == "S1_Top" & xr$method == "Random", ]
save(data.frame(method = c("Rmol", "Random"),
                x = c(s1_top$X_Coord[1], xr$X_Coord), y = c(s1_top$Y_Coord[1], xr$Y_Coord),
                side_um = 1000), "fig2a_roi_boxes.csv")
s2 <- s2_roi_path("xenium", "S1_Top")
save(data.frame(method = "S2omics", x = s2$x, y = s2$y), "fig2a_s2omics_outline.csv")
save(data.frame(axis = c("x", "y"), min = c(min(he_lim$x), min(he_lim$y)),
                max = c(max(he_lim$x), max(he_lim$y))), "fig2a_limits.csv")
save(data.frame(cell_type = names(XCOL), colour = unname(XCOL)), "fig2_bcxenium_cell_type_colours.csv")

# b: composition of the example section and its ROIs
ex <- comp_x[comp_x$sample_id == "S1_Top" & comp_x$region %in% c("whole_section", "Rmol", "S2omics", "Random"), ]
save(data.frame(region = method_name[as.character(ex$region)], cell_type = ex$cell_type,
                proportion = ex$prop), "fig2b_composition.csv")

# c: cells or spots per ROI
units <- do.call(rbind, Map(function(cmp, ds) {
  n <- unique(cmp[c("sample_id", "region", "n")])
  n <- n[n$region %in% c("Rmol", "S2omics", "Random"), ]
  data.frame(dataset = ds, section = n$sample_id, method = method_name[as.character(n$region)], units = n$n)
}, list(comp_x, comp_l, comp_i), c("BCxenium", "Data_ILC", "IMPRESS")))
save(units, "fig2c_roi_units.csv")

# d, e: agreement with the whole section, per section
agree <- function(f, comp_list) do.call(rbind, Map(function(cmp, ds) {
  a <- f(cmp); a <- a[order(a$sample_id, match(a$region, row_order)), ]
  data.frame(dataset = ds, section = a$sample_id,
                          method = method_name[as.character(a$region)], value = a$agreement)
}, comp_list, c("BCxenium", "Data_ILC", "IMPRESS")))
save(agree(cell_sample_agreement, list(comp_x, comp_l, comp_i)), "fig2d_celltype_similarity.csv")
save(agree(pathway_sample_agreement, list(pw_x, pw_l, pw_i)), "fig2e_pathway_correlation.csv")

# f: gene-wise correlation across sections
g <- gene_level_results
g <- g[order(match(g$dataset, unique(g$dataset)), g$gene, match(g$method, row_order)), ]
save(data.frame(dataset = dataset_names[as.character(g$dataset)], gene = g$gene,
                method = method_name[as.character(g$method)], rho = g$rho), "fig2f_gene_correlation.csv.gz")

# g: held-out accuracy (BCxenium, IMPRESS) or proportion correlation (Data_ILC),
# per section, repeat, method and cell type
rf <- function(acc, ds) {
  acc <- acc[acc$cell_type != "Other", ]
  acc$cell_type[acc$cell_type == "Firoblast"] <- "Fibroblast"
  acc$cell_type <- gsub(".", " ", acc$cell_type, fixed = TRUE)
  data.frame(dataset = ds, section = acc$sample_id, repeat_id = acc$repeat_id,
             method = method_name[as.character(acc$method)], cell_type = acc$cell_type,
             value = acc$accuracy, test_units = acc$total)
}
ilc_prop <- ilc_prop[order(ilc_prop$cell_type, match(ilc_prop$method, row_order),
                           ilc_prop$repeat_id, ilc_prop$sample_id), ]
save(rbind(rf(new_names(rf_cache$accuracy), "BCxenium"), rf(ilc_prop, "Data_ILC"),
           rf(new_names(readRDS(file.path(DATA, "results_1_to_5/result2/result2_cohort_rf_2fold50_celltype_accuracy_impress.rds"))$accuracy), "IMPRESS")),
     "fig2g_prediction.csv.gz")
cat("Fig. 2 data written to", out, "\n")
