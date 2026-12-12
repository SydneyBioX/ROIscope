# Write the figure-ready data for Supplementary Fig. 7: every IMPRESS section
# (n = 61) with its eight 1-mm ROIs (Amol for each of six pathways, random and
# S2omics). Inputs: result5/current_core_and_s2omics_roi_coordinates.csv, the
# downsampled cell table from result5_tumour_roi.R (15,000 cells per section)
# and the S2omics ROIs as returned (rotated, resized to 1 mm).

source("paths.R")
main <- file.path(data_root, "results_1_to_5")
r5 <- file.path(main, "result5")
out <- "../data/supp7"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pathways <- c(proliferation = "Proliferation", immune = "Immune", migration = "Migration",
              cell_adhesion = "Cell adhesion", inflammation = "Inflammation",
              metabolism = "Metabolism")

cells <- readRDS(file.path(r5, "tumour_roi", "impress_cells_downsampled.rds"))
cells$cell_type[cells$cell_type == "Firoblast"] <- "Fibroblast"
cells$cell_type[cells$cell_type == "unassigned"] <- "Unassigned"
write.csv(data.frame(section = cells$sid, x_um = round(cells$x), y_um = round(cells$y),
                     cell_type = cells$cell_type),
          gzfile(file.path(out, "supp7_cells.csv.gz")), row.names = FALSE)

# Square ROIs: pathway and random. S2omics: the four corners of the rotated square.
rois <- read.csv(file.path(r5, "current_core_and_s2omics_roi_coordinates.csv"))
rois <- rois[rois$method %in% c(names(pathways), "Random"), ]
squares <- data.frame(section = rois$sid,
                      roi = ifelse(rois$method == "Random", "Random", pathways[rois$method]),
                      x_um = round(rois$X_Coord_um, 1), y_um = round(rois$Y_Coord_um, 1), size_um = rois$box_um)
s2 <- read.csv(file.path(main, "s2omics_rotated", "s2omics_rotated_rois.csv"))
s2 <- s2[s2$dataset == "impress", ]
corners <- do.call(rbind, lapply(0:3, function(k) {
  data.frame(section = s2$sample_id, corner = k + 1, x_um = s2[[paste0("x", k)]],
             y_um = s2[[paste0("y", k)]])
}))
corners <- corners[order(corners$section, corners$corner), ]
write.csv(squares, file.path(out, "supp7_rois.csv"), row.names = FALSE)
write.csv(corners, file.path(out, "supp7_s2omics_rois.csv"), row.names = FALSE)

features <- read.csv(file.path(r5, "all_method_24_feature_model_input.csv"), check.names = FALSE)
resp <- unique(features[features$method == "metabolism", c("sid", "truth")])
write.csv(data.frame(section = resp$sid, response = ifelse(resp$truth == 1, "pCR", "non-pCR")),
          file.path(out, "supp7_response.csv"), row.names = FALSE)

stopifnot(length(unique(cells$sid)) == 61, nrow(resp) == 61,
          all(table(squares$section) == 7))
cat("Supplementary Fig. 7 data written to", out, "\n")
