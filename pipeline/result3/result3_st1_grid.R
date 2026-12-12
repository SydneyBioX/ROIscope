#!/usr/bin/env Rscript

# Exploratory Result 3 view: systematic 4 x 5 partition of ST1.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(png)
  library(jsonlite)
})

source("paths.R")
root <- data_root
ilc_dir <- file.path(root, "ILC", "ilc_data")
sample_id <- "ST1"
n_cols <- as.integer(Sys.getenv("ROISCOPE_GRID_NCOLS", "5"))
n_rows <- as.integer(Sys.getenv("ROISCOPE_GRID_NROWS", "4"))
stopifnot(is.finite(n_cols), is.finite(n_rows), n_cols >= 2L, n_rows >= 2L)
n_regions <- n_cols * n_rows
grid_id_label <- paste0("grid", n_regions)
out <- file.path(root, "results_1_to_5", "result3", paste0("result3_", grid_id_label,
  "_st1"))
save_outputs <- !identical(Sys.getenv("ROISCOPE_SAVE_INTERMEDIATE"), "0")
if (save_outputs) dir.create(out, recursive = TRUE, showWarnings = FALSE)

spots_all <- read.csv(file.path(ilc_dir, "bc_spots_um.csv"),
  stringsAsFactors = FALSE)
morph_all <- read.csv(file.path(ilc_dir, "STutility_spot_metadata.csv"),
  stringsAsFactors = FALSE)
spots <- spots_all[spots_all$sample_id == sample_id, ]
morph <- morph_all[morph_all$ST == sample_id,
  c("raw_barcode", "morph_class")]
spots$morph_class <- morph$morph_class[match(spots$barcode, morph$raw_barcode)]
spots <- spots[!is.na(spots$cell_type) & !is.na(spots$morph_class), ]

x_edges <- seq(min(spots$x_um), max(spots$x_um), length.out = n_cols + 1L)
y_edges <- seq(min(spots$y_um), max(spots$y_um), length.out = n_rows + 1L)
spots$grid_col <- as.integer(cut(spots$x_um, x_edges,
  include.lowest = TRUE, labels = FALSE))
spots$grid_row <- as.integer(cut(spots$y_um, y_edges,
  include.lowest = TRUE, labels = FALSE))
spots$grid_slot <- (spots$grid_row - 1L) * n_cols + spots$grid_col

# The optional background filter is used by the 8 x 8 version.  Estimate the
# glass/background fraction from a regular lattice of registered H&E pixels.
# The slide background is slightly pink rather than pure RGB white, hence the
# configurable 0.82 lower-channel threshold.  Patches with >50% background are
# excluded from the pairwise analysis and are not assigned a displayed ID.
filter_white <- identical(Sys.getenv("ROISCOPE_FILTER_WHITE_PATCHES"), "1")
if (filter_white) {
  positions <- read.csv(file.path(ilc_dir, "tissue_positions_all",
    "ST1_tissue_positions.csv"), header = FALSE,
    col.names = c("barcode", "in_tissue", "array_row", "array_col",
      "pxl_row", "pxl_col"))
  registered <- inner_join(spots,
    positions[, c("barcode", "pxl_row", "pxl_col")], by = "barcode")
  scale_factor <- fromJSON(file.path(ilc_dir,
    "spaceRanger_st1_scalefactors.json"))$tissue_hires_scalef
  fit_x <- lm(pxl_col ~ x_um + y_um, data = registered)
  fit_y <- lm(pxl_row ~ x_um + y_um, data = registered)
  to_hires <- function(x_um, y_um) data.frame(
    x = predict(fit_x, data.frame(x_um, y_um)) * scale_factor,
    y = predict(fit_y, data.frame(x_um, y_um)) * scale_factor)
  he_image <- readPNG(file.path(ilc_dir,
    "spaceRanger_st1_tissue_hires.png"))
  image_width <- dim(he_image)[2]
  image_height <- dim(he_image)[1]
  white_threshold <- suppressWarnings(as.numeric(Sys.getenv(
    "ROISCOPE_WHITE_RGB_THRESHOLD", "0.82")))
  white_fraction <- function(slot) {
    row <- (slot - 1L) %/% n_cols + 1L
    col <- (slot - 1L) %% n_cols + 1L
    sample_grid <- expand.grid(
      x_um = seq(x_edges[col], x_edges[col + 1L], length.out = 80L),
      y_um = seq(y_edges[row], y_edges[row + 1L], length.out = 80L))
    pixels <- to_hires(sample_grid$x_um, sample_grid$y_um)
    px <- round(pixels$x)
    py <- round(pixels$y)
    inside <- px >= 1L & px <= image_width & py >= 1L &
      py <= image_height
    if (!any(inside)) return(1)
    channels <- seq_len(min(3L, dim(he_image)[3]))
    rgb <- vapply(channels, function(channel) {
      he_image[cbind(py[inside], px[inside], channel)]
    }, numeric(sum(inside)))
    mean(apply(rgb, 1L, min) > white_threshold)
  }
  slot_white_fraction <- vapply(seq_len(n_regions), white_fraction,
    numeric(1))
  valid_slots <- which(slot_white_fraction <= 0.5)
} else {
  slot_white_fraction <- rep(NA_real_, n_regions)
  valid_slots <- seq_len(n_regions)
}

# A direct occupancy filter is preferable when the pale slide background has
# colour values similar to lightly stained tissue. Counts refer to spots with
# both cell-type and morphology annotations, which are the observations used
# in the composition vectors below.
min_patch_spots <- suppressWarnings(as.integer(Sys.getenv(
  "ROISCOPE_MIN_PATCH_SPOTS", "0")))
if (!is.finite(min_patch_spots) || min_patch_spots < 0L) min_patch_spots <- 0L
slot_spot_counts <- tabulate(spots$grid_slot, nbins = n_regions)
valid_slots <- intersect(valid_slots,
  which(slot_spot_counts >= min_patch_spots))
spots$grid_id <- match(spots$grid_slot, valid_slots)
spots <- spots[!is.na(spots$grid_id), ]

cell_levels <- sort(unique(spots$cell_type))
morph_levels <- sort(unique(spots$morph_class))
composition <- function(x, levels) {
  as.numeric(prop.table(table(factor(x, levels = levels))))
}
jsd <- function(p, q) {
  midpoint <- (p + q) / 2
  kl <- function(a, b) {
    keep <- a > 0
    sum(a[keep] * log(a[keep] / b[keep]))
  }
  0.5 * kl(p, midpoint) + 0.5 * kl(q, midpoint)
}

grid_profiles <- lapply(seq_along(valid_slots), function(id) {
  z <- spots[spots$grid_id == id, ]
  slot <- valid_slots[id]
  row <- (slot - 1L) %/% n_cols + 1L
  col <- (slot - 1L) %% n_cols + 1L
  list(grid_id = id, grid_slot = slot, grid_row = row, grid_col = col,
    white_fraction = slot_white_fraction[slot], n_spots = nrow(z),
    cell = composition(z$cell_type, cell_levels),
    morph = composition(z$morph_class, morph_levels))
})
grid_summary <- bind_rows(lapply(grid_profiles, function(z) {
  data.frame(grid_id = z$grid_id, grid_slot = z$grid_slot,
    grid_row = z$grid_row, grid_col = z$grid_col,
    white_fraction = z$white_fraction, n_spots = z$n_spots)
}))
if (save_outputs) write.csv(grid_summary, file.path(out,
  paste0("ST1_", grid_id_label, "_regions.csv")), row.names = FALSE)

pair_index <- combn(seq_along(grid_profiles), 2L)
pairwise <- bind_rows(lapply(seq_len(ncol(pair_index)), function(i) {
  id1 <- pair_index[1, i]
  id2 <- pair_index[2, i]
  a <- grid_profiles[[id1]]
  b <- grid_profiles[[id2]]
  data.frame(region_1 = id1, region_2 = id2,
    pair = paste(id1, id2, sep = "-") ,
    morphology_jsd = jsd(a$morph, b$morph),
    cell_type_jsd = jsd(a$cell, b$cell),
    centroid_distance = sqrt((a$grid_col - b$grid_col)^2 +
      (a$grid_row - b$grid_row)^2))
}))
pairwise$morphology_concordance <- 1 - pairwise$morphology_jsd / log(2)
pairwise$cell_type_concordance <- 1 - pairwise$cell_type_jsd / log(2)
if (save_outputs) write.csv(pairwise, file.path(out,
  paste0("ST1_", grid_id_label, "_pairwise_composition.csv")),
  row.names = FALSE)
pairwise_valid <- pairwise[
  is.finite(pairwise$morphology_concordance) &
    is.finite(pairwise$cell_type_concordance), , drop = FALSE]

# Select the two pairs closest to the opposing corners of the pairwise scatter.
# Ranks give morphology and cell-type divergence equal weight without assuming
# that the two empirical JSD ranges are identical.
n_pairs <- nrow(pairwise_valid)
pairwise_valid$morph_low <- 1 - rank(pairwise_valid$morphology_jsd,
  ties.method = "average") / n_pairs
pairwise_valid$morph_high <- rank(pairwise_valid$morphology_jsd,
  ties.method = "average") / n_pairs
pairwise_valid$cell_low <- 1 - rank(pairwise_valid$cell_type_jsd,
  ties.method = "average") / n_pairs
pairwise_valid$cell_high <- rank(pairwise_valid$cell_type_jsd,
  ties.method = "average") / n_pairs
pairwise_valid$morph_matched_score <- pairwise_valid$morph_low +
  pairwise_valid$cell_high
pairwise_valid$cell_matched_score <- pairwise_valid$cell_low +
  pairwise_valid$morph_high
selected_pairs <- bind_rows(
  pairwise_valid[which.max(pairwise_valid$morph_matched_score), ] |>
    mutate(selection = "Morphology matched; cell type divergent"),
  pairwise_valid[which.max(pairwise_valid$cell_matched_score), ] |>
    mutate(selection = "Cell type matched; morphology divergent"))
selected_pairs$selection <- factor(selected_pairs$selection,
  levels = c("Morphology matched; cell type divergent",
    "Cell type matched; morphology divergent"))
if (save_outputs) write.csv(selected_pairs[, c("selection", "region_1", "region_2", "pair",
  "morphology_jsd", "cell_type_jsd", "morphology_concordance",
  "cell_type_concordance")],
  file.path(out,
    paste0("ST1_", grid_id_label, "_selected_discordant_pairs.csv")),
  row.names = FALSE)

# Register physical coordinates to the Space Ranger H&E image. The filtered
# version already did this above while estimating patch background.
if (!filter_white) {
  positions <- read.csv(file.path(ilc_dir, "tissue_positions_all",
    "ST1_tissue_positions.csv"), header = FALSE,
    col.names = c("barcode", "in_tissue", "array_row", "array_col",
      "pxl_row", "pxl_col"))
  registered <- inner_join(spots,
    positions[, c("barcode", "pxl_row", "pxl_col")], by = "barcode")
  scale_factor <- fromJSON(file.path(ilc_dir,
    "spaceRanger_st1_scalefactors.json"))$tissue_hires_scalef
  fit_x <- lm(pxl_col ~ x_um + y_um, data = registered)
  fit_y <- lm(pxl_row ~ x_um + y_um, data = registered)
  to_hires <- function(x_um, y_um) data.frame(
    x = predict(fit_x, data.frame(x_um, y_um)) * scale_factor,
    y = predict(fit_y, data.frame(x_um, y_um)) * scale_factor)
  he_image <- readPNG(file.path(ilc_dir,
    "spaceRanger_st1_tissue_hires.png"))
  image_width <- dim(he_image)[2]
  image_height <- dim(he_image)[1]
}

grid_outline_polygons <- bind_rows(lapply(seq_len(n_regions), function(slot) {
  row <- (slot - 1L) %/% n_cols + 1L
  col <- (slot - 1L) %% n_cols + 1L
  p <- to_hires(c(x_edges[col], x_edges[col + 1L], x_edges[col + 1L],
    x_edges[col], x_edges[col]), c(y_edges[row], y_edges[row],
    y_edges[row + 1L], y_edges[row + 1L], y_edges[row]))
  p$grid_slot <- slot
  p
}))

grid_polygons <- bind_rows(lapply(seq_len(nrow(grid_summary)), function(i) {
  z <- grid_summary[i, ]
  x0 <- x_edges[z$grid_col]
  x1 <- x_edges[z$grid_col + 1L]
  y0 <- y_edges[z$grid_row]
  y1 <- y_edges[z$grid_row + 1L]
  p <- to_hires(c(x0, x1, x1, x0, x0), c(y0, y0, y1, y1, y0))
  p$grid_id <- z$grid_id
  p
}))
grid_centres <- bind_rows(lapply(seq_len(nrow(grid_summary)), function(i) {
  z <- grid_summary[i, ]
  p <- to_hires(mean(x_edges[c(z$grid_col, z$grid_col + 1L)]),
    mean(y_edges[c(z$grid_row, z$grid_row + 1L)]))
  data.frame(p, grid_id = z$grid_id)
}))
selection_colours <- c(
  "Morphology matched; cell type divergent" = "#2B6F9E",
  "Cell type matched; morphology divergent" = "#D97924")
highlight_lookup <- bind_rows(lapply(seq_len(nrow(selected_pairs)), function(i) {
  data.frame(grid_id = c(selected_pairs$region_1[i],
    selected_pairs$region_2[i]), selection = selected_pairs$selection[i])
}))
highlight_polygons <- inner_join(grid_polygons, highlight_lookup,
  by = "grid_id")
spot_pixels <- to_hires(spots$x_um, spots$y_um)
pad <- 0.025 * max(diff(range(spot_pixels$x)), diff(range(spot_pixels$y)))
map_x <- pmax(0, range(spot_pixels$x) + c(-pad, pad))
map_y <- pmax(0, range(spot_pixels$y) + c(-pad, pad))
map_x[2] <- min(map_x[2], image_width)
map_y[2] <- min(map_y[2], image_height)

font_scale <- 4
theme_grid <- theme_classic(base_size = 12 * font_scale) +
  theme(axis.text = element_text(colour = "black", size = 9 * font_scale),
    axis.title = element_text(colour = "black", size = 10 * font_scale),
    plot.title = element_text(face = "bold", size = 12.5 * font_scale),
    plot.subtitle = element_text(size = 9.5 * font_scale, colour = "grey25"),
    plot.tag = element_text(face = "bold", size = 17 * font_scale),
    legend.title = element_blank(), legend.text = element_text(size = 8 * font_scale),
    plot.margin = margin(5, 5, 5, 5))

p_he <- ggplot() +
  annotation_raster(he_image, xmin = 0, xmax = image_width,
    ymin = 0, ymax = image_height) +
  geom_path(data = grid_outline_polygons, aes(x, y, group = grid_slot),
    colour = "white", linewidth = 0.75) +
  geom_path(data = highlight_polygons,
    aes(x, y, group = interaction(selection, grid_id), colour = selection),
    linewidth = 1.35) +
  geom_text(data = grid_centres, aes(x, y, label = grid_id),
    colour = "white", fontface = "bold", size = 2.9 * font_scale) +
  scale_colour_manual(values = selection_colours, guide = "none") +
  scale_y_reverse(limits = rev(map_y), expand = c(0, 0)) +
  coord_fixed(xlim = map_x, expand = FALSE) +
  labs(tag = "A", title = NULL) +
  theme_void() +
  theme(plot.tag = element_text(face = "bold", size = 17 * font_scale),
    plot.title = element_text(face = "bold", size = 12.5 * font_scale),
    plot.subtitle = element_text(size = 9.5 * font_scale, colour = "grey25"),
    panel.border = element_rect(colour = "grey25", fill = NA,
      linewidth = 0.4), plot.margin = margin(5, 5, 5, 5))

pair_r <- cor(pairwise_valid$morphology_concordance,
  pairwise_valid$cell_type_concordance,
  method = "pearson")
pair_lower <- floor(min(c(pairwise_valid$morphology_concordance,
  pairwise_valid$cell_type_concordance)) * 20) / 20
p_pair <- ggplot(pairwise_valid,
  aes(morphology_concordance, cell_type_concordance)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey70",
    linetype = "dashed", linewidth = 0.45) +
  geom_point(size = 2, alpha = 0.62, colour = "#3F3F3F") +
  geom_point(data = selected_pairs,
    aes(morphology_concordance, cell_type_concordance,
      colour = selection),
    inherit.aes = FALSE, size = 7, alpha = 1) +
  geom_label(data = selected_pairs,
    aes(morphology_concordance, cell_type_concordance, colour = selection,
      label = sprintf("(R%d, R%d)", pmin(region_1, region_2), pmax(region_1, region_2)),
      hjust = ifelse(morphology_concordance > 0.85, 1.2, -0.2)),
    inherit.aes = FALSE, size = 3.2 * font_scale, fontface = "bold", show.legend = FALSE,
    fill = "white", label.size = 0, label.padding = unit(0.12, "lines")) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
    colour = "#2B6F9E", fill = "#A7C6DA", linewidth = 0.8, alpha = 0.25) +
  annotate("label", x = pair_lower + 0.02, y = 0.99,
    label = sprintf("r = %.2f", pair_r),
    hjust = 0, vjust = 1, size = 2.9 * font_scale, colour = "grey20",
    fill = scales::alpha("white", 0.88), linewidth = 0) +
  scale_x_continuous(limits = c(pair_lower, 1.03),
    breaks = scales::breaks_pretty(n = 4),
    labels = scales::number_format(accuracy = 0.01),
    expand = c(0, 0)) +
  scale_y_continuous(limits = c(pair_lower, 1.03),
    breaks = scales::breaks_pretty(n = 4),
    labels = scales::number_format(accuracy = 0.01),
    expand = c(0, 0)) +
  scale_colour_manual(values = selection_colours, name = NULL) +
  coord_equal() +
  labs(tag = "B", title = NULL,
    x = "Morphology composition concordance",
    y = "Cell-type composition concordance") + theme_grid +
  theme(legend.position = "bottom",
    axis.title = element_text(size = 9.5 * font_scale,
      colour = "black", lineheight = 0.9))

morph_palette <- c(
  "Acellular_stroma" = "#D8C4A8", "Canal_galactophore" = "#7EA6A1",
  "Cellular_stroma" = "#A7C6DA", "Fat_tissue" = "#E8D86F",
  "Tumor" = "#B85C5C")
cell_palette <- c(
  "B.cells" = "#6B8ECA", "CAFs" = "#D08A3D",
  "Cancer.Epithelial" = "#A94F5C", "Endothelial" = "#4C9A8A",
  "Myeloid" = "#789A49", "Normal.Epithelial" = "#D3B84B",
  "Plasmablasts" = "#8A6FA8", "PVL" = "#8A7662",
  "T.cells" = "#D47FA6")
pretty_label <- function(x) gsub("[_.]", " ", x)

pair_bar <- function(selection_index, modality, tag = NULL) {
  selected <- selected_pairs[selection_index, ]
  ids <- c(selected$region_1, selected$region_2)
  if (modality == "Morphology") {
    levels <- morph_levels
    palette <- morph_palette
    concordance <- selected$morphology_concordance
    vectors <- lapply(ids, function(id) grid_profiles[[id]]$morph)
  } else {
    levels <- cell_levels
    palette <- cell_palette
    concordance <- selected$cell_type_concordance
    vectors <- lapply(ids, function(id) grid_profiles[[id]]$cell)
  }
  data <- bind_rows(lapply(seq_along(ids), function(i) {
    data.frame(region = paste("Region", ids[i]), category = levels,
      proportion = vectors[[i]])
  }))
  data$region <- factor(data$region, levels = paste("Region", ids))
  data$category <- factor(data$category, levels = levels)
  ggplot(data, aes(region, proportion, fill = category)) +
    geom_col(width = 0.52, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = palette, labels = pretty_label, drop = FALSE) +
    scale_x_discrete(labels = function(x) sub("Region ", "R", x,
      fixed = TRUE)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
      labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
    labs(tag = tag, title = NULL, x = NULL,
      y = paste(modality, "composition"), fill = NULL) + theme_grid +
    theme(aspect.ratio = 1.1,
      legend.position = "right",
      legend.key.size = grid::unit(3.7, "mm"),
      legend.text = element_text(size = 8 * font_scale))
}

roi_zoom <- function(grid_id, selection_index, tag = NULL) {
  polygon <- grid_polygons[grid_polygons$grid_id == grid_id, ]
  x_limits <- range(polygon$x)
  y_limits <- range(polygon$y)
  # cropped exactly to the region; the coloured panel border marks its edge
  x_limits <- pmax(0, x_limits)
  y_limits <- pmax(0, y_limits)
  x_limits[2] <- min(image_width, x_limits[2])
  y_limits[2] <- min(image_height, y_limits[2])
  selection <- as.character(selected_pairs$selection[selection_index])
  border_colour <- unname(selection_colours[selection])
  # embed only the region's pixels (pixel i spans [i - 1, i]), not the whole slide behind a clip,
  # so the PDF holds a cropped image that cannot shift against its frame
  px <- c(floor(x_limits[1]), ceiling(x_limits[2]))
  py <- c(floor(y_limits[1]), ceiling(y_limits[2]))
  ggplot() +
    annotation_raster(he_image[(py[1] + 1):py[2], (px[1] + 1):px[2], , drop = FALSE],
      xmin = px[1], xmax = px[2], ymin = py[1], ymax = py[2]) +
    geom_path(data = polygon, aes(x, y), colour = border_colour,
      linewidth = 1.6) +
    scale_y_reverse(limits = rev(y_limits), expand = c(0, 0)) +
    coord_fixed(xlim = x_limits, expand = FALSE) +
    labs(tag = tag, x = paste("Region", grid_id)) +
    theme_void() +
    theme(
      axis.title.x = element_text(face = "bold", size = 10 * font_scale,
        margin = margin(t = 5)),
      plot.tag = element_text(face = "bold", size = 17 * font_scale),
      panel.border = element_rect(colour = border_colour, fill = NA,
        linewidth = 1.2),
      plot.margin = margin(5, 5, 5, 5))
}

pair_one_content <- (roi_zoom(selected_pairs$region_1[1], 1, "C") |
  roi_zoom(selected_pairs$region_2[1], 1) |
  pair_bar(1, "Morphology") |
  pair_bar(1, "Cell type")) +
  plot_annotation(title = NULL,
    subtitle = NULL,
    theme = theme(plot.title = element_text(face = "bold",
      size = 12.5 * font_scale),
      plot.subtitle = element_text(size = 8.5 * font_scale,
        colour = "grey25")))
pair_two_content <- (roi_zoom(selected_pairs$region_1[2], 2, "D") |
  roi_zoom(selected_pairs$region_2[2], 2) |
  pair_bar(2, "Morphology") |
  pair_bar(2, "Cell type")) +
  plot_annotation(title = NULL,
    subtitle = NULL,
    theme = theme(plot.title = element_text(face = "bold",
      size = 12.5 * font_scale),
      plot.subtitle = element_text(size = 8.5 * font_scale,
        colour = "grey25")))
pair_one <- wrap_elements(full = pair_one_content)
pair_two <- wrap_elements(full = pair_two_content)

# Standalone zoom exports for straightforward placement in Illustrator.
zoom_export_theme <- theme(
  axis.title.x = element_text(face = "bold", size = 14,
    margin = margin(t = 4)),
  plot.tag = element_blank(),
  plot.margin = margin(2, 2, 2, 2))
zoom_plots <- list(
  morphology_region_1 = roi_zoom(selected_pairs$region_1[1], 1) +
    zoom_export_theme,
  morphology_region_2 = roi_zoom(selected_pairs$region_2[1], 1) +
    zoom_export_theme,
  cell_type_region_1 = roi_zoom(selected_pairs$region_1[2], 2) +
    zoom_export_theme,
  cell_type_region_2 = roi_zoom(selected_pairs$region_2[2], 2) +
    zoom_export_theme)
if (save_outputs) for (zoom_name in names(zoom_plots)) {
  ggsave(file.path(out, paste0("supp_result3_", grid_id_label,
    "_zoom_", zoom_name, ".pdf")), zoom_plots[[zoom_name]],
    width = 3.4, height = 3.4, bg = "white")
}
zoom_morphology <- (zoom_plots$morphology_region_1 |
  zoom_plots$morphology_region_2) +
  plot_annotation(title = "Morphology matched",
    theme = theme(plot.title = element_text(face = "bold", size = 16)))
zoom_cell_type <- (zoom_plots$cell_type_region_1 |
  zoom_plots$cell_type_region_2) +
  plot_annotation(title = "Cell type matched",
    theme = theme(plot.title = element_text(face = "bold", size = 16)))
zoom_figure <- wrap_elements(full = zoom_morphology) /
  wrap_elements(full = zoom_cell_type) +
  plot_layout(heights = c(1, 1))
if (save_outputs) ggsave(file.path(out, paste0("supp_result3_", grid_id_label,
  "_zoomed_regions.pdf")), zoom_figure,
  width = 7.2, height = 7.6, bg = "white")

top_content <- (p_he | p_pair) + plot_layout(widths = c(0.9, 1.1))
top_row <- (plot_spacer() | top_content | plot_spacer()) +
  plot_layout(widths = c(0.1, 1.8, 0.1))
figure <- top_row /
  pair_one / pair_two +
  plot_layout(heights = c(1, 1.35, 1.35)) +
  plot_annotation(
    title = if (n_regions == 20L) {
      "Pairwise H&E morphology and molecular cell-type similarity across ST1"
    } else {
      sprintf("Pairwise H&E morphology and molecular cell-type similarity across ST1 (%d × %d grid)",
        n_cols, n_rows)
    },
    theme = theme(plot.title = element_text(face = "bold", size = 16 * font_scale),
      plot.subtitle = element_text(size = 9.5 * font_scale)))

figure_stem <- paste0("supp_result3_", grid_id_label, "_pairwise_ST1")
grid_export_width <- as.numeric(Sys.getenv("ROISCOPE_GRID_EXPORT_WIDTH", "48"))
grid_export_height <- grid_export_width * 40 / 48
if (save_outputs) {
  saveRDS(figure, file.path(out, paste0(figure_stem, ".rds")))
  ggsave(file.path(out, paste0(figure_stem, ".png")), figure,
    width = grid_export_width, height = grid_export_height,
    dpi = 120, bg = "white")
  ggsave(file.path(out, paste0(figure_stem, ".pdf")), figure,
    width = grid_export_width, height = grid_export_height, bg = "white")
  message("Saved ST1 grid view to: ", out)
}
