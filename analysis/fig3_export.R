# Write the figure-ready data for Fig. 3 (one file per panel).
# a-h come from the 8 x 8 grid analysis of Data_ILC section ST1
# (result3_st1_grid.R); i from the cohort comparison of ROI and whole section
# (result3_cohort_roi_whole_section.R, saved per section).

suppressPackageStartupMessages(library(png))

source("paths.R")
paper_dir <- file.path(data_root, "results_1_to_5")
grid_script <- "../pipeline/result3/result3_st1_grid.R"
# Same settings as the published figure (result3_figure.R).
Sys.setenv(ROISCOPE_GRID_NCOLS = "8", ROISCOPE_GRID_NROWS = "8",
           ROISCOPE_FILTER_WHITE_PATCHES = "0", ROISCOPE_MIN_PATCH_SPOTS = "20",
           ROISCOPE_SAVE_INTERMEDIATE = "0")
source(grid_script)
out <- "../data/fig3"   # set after sourcing: the grid script has its own `out`
dir.create(out, recursive = TRUE, showWarnings = FALSE)

save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)
label <- function(x) gsub("[_.]", " ", x)

# Every ST1 spot with both annotations, in H&E pixel coordinates.
map <- spots_all[spots_all$sample_id == sample_id, ]
map$morph_class <- morph_all$morph_class[match(
  map$barcode, morph_all$raw_barcode[morph_all$ST == sample_id])]
map <- map[!is.na(map$cell_type) & !is.na(map$morph_class), ]
px <- to_hires(map$x_um, map$y_um)

# Crop of the H&E around the tissue
pad <- 0.025 * max(diff(range(px$x)), diff(range(px$y)))
xl <- round(pmin(pmax(0, range(px$x) + c(-pad, pad)), image_width))
yl <- round(pmin(pmax(0, range(px$y) + c(-pad, pad)), image_height))
writePNG(he_image[(yl[1] + 1):yl[2], (xl[1] + 1):xl[2], 1:3], file.path(out, "fig3a_he.png"))
save(data.frame(axis = c("x", "y"), min = c(xl[1], yl[1]), max = c(xl[2], yl[2])),
     "fig3a_he_extent.csv")

# Selected pairs: d/e is the morphology-matched pair, f/g the cell-type-matched pair
pairs <- data.frame(panel = c("d", "f"),
                    matched = c("Morphology", "Cell type"),
                    region_1 = selected_pairs$region_1, region_2 = selected_pairs$region_2,
                    morphology_concordance = selected_pairs$morphology_concordance,
                    cell_type_concordance = selected_pairs$cell_type_concordance)
save(pairs, "fig3_selected_pairs.csv")
pair_of <- function(id) pairs$matched[pairs$region_1 == id | pairs$region_2 == id][1]

# a: grid (every slot, white) and numbered regions that enter the analysis
save(grid_outline_polygons, "fig3a_grid_outlines.csv")
centres <- grid_centres
centres$pair <- vapply(centres$grid_id, pair_of, "")
save(centres, "fig3a_region_centres.csv")
sel <- grid_polygons[grid_polygons$grid_id %in% c(pairs$region_1, pairs$region_2), ]
sel$pair <- vapply(sel$grid_id, pair_of, "")
save(sel, "fig3a_selected_outlines.csv")

# b, c: spot maps
save(data.frame(x = px$x, y = px$y, cell_type = label(map$cell_type),
                morphology = label(map$morph_class)), "fig3bc_spots.csv")

# d, f: H&E of each selected region (cropped to the region)
for (id in c(pairs$region_1, pairs$region_2)) {
  p <- grid_polygons[grid_polygons$grid_id == id, ]
  x <- c(floor(max(0, min(p$x))), ceiling(min(image_width, max(p$x))))
  y <- c(floor(max(0, min(p$y))), ceiling(min(image_height, max(p$y))))
  writePNG(he_image[(y[1] + 1):y[2], (x[1] + 1):x[2], 1:3],
           file.path(out, sprintf("fig3df_region%02d.png", id)))
}

# e, g: morphology and cell-type composition of the selected regions
comp <- do.call(rbind, lapply(c(pairs$region_1, pairs$region_2), function(id) rbind(
  data.frame(region = id, modality = "Morphology", class = label(morph_levels),
             proportion = grid_profiles[[id]]$morph),
  data.frame(region = id, modality = "Cell type", class = label(cell_levels),
             proportion = grid_profiles[[id]]$cell))))
comp$pair <- vapply(comp$region, pair_of, "")
save(comp, "fig3eg_region_composition.csv")

# Colours used for the classes in b, c, e and g
save(rbind(data.frame(modality = "Cell type", class = label(names(cell_palette)),
                      colour = unname(cell_palette)),
           data.frame(modality = "Morphology", class = label(names(morph_palette)),
                      colour = unname(morph_palette))), "fig3_class_colours.csv")

# h: concordance of every pair of regions
save(pairwise_valid[, c("region_1", "region_2", "morphology_concordance",
                        "cell_type_concordance")], "fig3h_region_pairs.csv")

# i: ROI against whole section, per section and strategy
m <- new_names(read.csv(file.path(paper_dir, "result3", "result3_cohort_roi_wsi_correlations",
                        "roi_wsi_per_sample_metrics.csv")))
m <- m[m$modality %in% c("Cell type", "Morphology"), c("sample_id", "method", "modality", "agreement")]
m$method <- sub("+", " + ", m$method, fixed = TRUE)
names(m)[1] <- "section"
save(m, "fig3i_roi_concordance.csv")

cat(sprintf("Fig. 3 data written to %s: %d region pairs, r = %.2f; pairs %s\n", out,
            nrow(pairwise_valid), pair_r,
            paste(sprintf("%d-%d", pairs$region_1, pairs$region_2), collapse = ", ")))
