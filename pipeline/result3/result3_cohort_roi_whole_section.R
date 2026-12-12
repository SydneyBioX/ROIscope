#!/usr/bin/env Rscript

# Cohort-wide agreement between selected 1-mm ROIs and matched whole slides.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
})

source("paths.R")
root <- data_root
run_root <- file.path(root, "github", "local_data",
  "roiscope_grid_runs", "ilc")
ilc_dir <- file.path(root, "ILC", "ilc_data")
out_name <- Sys.getenv("ROISCOPE_COHORT_OUTPUT_DIR",
  "result3_cohort_roi_wsi_correlations")
out <- file.path(root, "results_1_to_5", "result3", out_name)
save_outputs <- !identical(Sys.getenv("ROISCOPE_SAVE_INTERMEDIATE"), "0")
if (save_outputs) dir.create(out, recursive = TRUE, showWarnings = FALSE)

box_um <- 1000
half <- box_um / 2
method_order <- c("Rmol", "Rmorph", "Rmol+Rmorph", "S2omics", "Random")
method_colours <- c(Rmol = "#D97924", Rmorph = "#2B6F9E",
  `Rmol+Rmorph` = "#8A6FA8", S2omics = "#4C9A8A",
  Random = "#777777")
three_methods_only <- identical(
  Sys.getenv("ROISCOPE_THREE_METHODS_ONLY"), "1")

all_best <- new_names(read.csv(file.path(run_root, "all_best_single_objectives.csv"),
  check.names = FALSE, stringsAsFactors = FALSE))
sample_ids <- sort(unique(all_best$sample_id))
spots_all <- read.csv(file.path(ilc_dir, "bc_spots_um.csv"),
  stringsAsFactors = FALSE)
morph_all <- read.csv(file.path(ilc_dir, "STutility_spot_metadata.csv"),
  stringsAsFactors = FALSE)
s2omics_rois <- read.csv(file.path(ilc_dir,
  "ilc_s2omics_roi_registered.csv"), stringsAsFactors = FALSE)
# Random = the seeded eligible-grid draw used in Fig. 4 (result4/result4_masked_rebuild.R), the same rule as
# BCxenium and IMPRESS: windows fully inside the tissue mask with >= 30 spots.
random_rois <- read.csv(file.path(root, "results_1_to_5", "result4", "masked_result4_rois.csv"),
  stringsAsFactors = FALSE) |>
  filter(method == "Random") |> transmute(sample_id, x = X_Coord, y = Y_Coord, box_um)

cell_levels <- sort(unique(spots_all$cell_type[!is.na(spots_all$cell_type)]))
morph_levels <- sort(unique(morph_all$morph_class[
  !is.na(morph_all$morph_class) & morph_all$morph_class != ""]))

norm01 <- function(x) {
  bounds <- range(x, na.rm = TRUE)
  if (!all(is.finite(bounds)) || diff(bounds) == 0) return(rep(0.5, length(x)))
  (x - bounds[1]) / diff(bounds)
}
select_joint <- function(grid) {
  valid <- grid$eligible %in% TRUE & is.finite(grid$Rmol) &
    is.finite(grid$Rmorph)
  scaled_cell <- norm01(grid$Rmol[valid])
  scaled_morph <- norm01(grid$Rmorph[valid])
  distance <- sqrt((1 - scaled_cell)^2 + (1 - scaled_morph)^2)
  grid[which(valid)[which.min(distance)], , drop = FALSE]
}
composition <- function(x, levels) {
  as.numeric(prop.table(table(factor(x, levels = levels))))
}
safe_cor <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3L || sd(x[keep]) == 0 || sd(y[keep]) == 0)
    return(NA_real_)
  cor(x[keep], y[keep], method = "pearson")
}
jsd <- function(p, q) {
  midpoint <- (p + q) / 2
  kl <- function(a, b) {
    keep <- a > 0
    sum(a[keep] * log(a[keep] / b[keep]))
  }
  0.5 * kl(p, midpoint) + 0.5 * kl(q, midpoint)
}
point_in_polygon <- function(x, y, px, py) {
  n <- length(px)
  inside <- rep(FALSE, length(x))
  j <- n
  for (i in seq_len(n)) {
    crosses <- ((py[i] > y) != (py[j] > y)) &
      (x < (px[j] - px[i]) * (y - py[i]) /
        (py[j] - py[i] + .Machine$double.eps) + px[i])
    inside <- xor(inside, crosses)
    j <- i
  }
  inside
}

roi_rows <- list()
component_rows <- list()
metric_rows <- list()

for (sample_id in sample_ids) {
  grid_path <- file.path(run_root, sample_id, "grid_scores.csv.gz")
  pathway_path <- file.path(ilc_dir, "pathway_scores",
    paste0(sample_id, ".csv"))
  if (!file.exists(grid_path) || !file.exists(pathway_path)) next

  grid <- new_names(read.csv(gzfile(grid_path), check.names = FALSE))
  single <- all_best[all_best$sample_id == sample_id &
    all_best$objective %in% c("Rmol", "Rmorph"), ]
  s2_row <- s2omics_rois[s2omics_rois$sample_id == sample_id, ]
  random_row <- random_rois[random_rois$sample_id == sample_id, ]
  if (!all(c("Rmol", "Rmorph") %in% single$objective) ||
      nrow(s2_row) != 1L || nrow(random_row) != 1L) next
  selected <- bind_rows(
    single[single$objective == "Rmol", ] |>
      mutate(method = "Rmol", roi_shape = "box"),
    single[single$objective == "Rmorph", ] |>
      mutate(method = "Rmorph", roi_shape = "box"),
    select_joint(grid) |>
      mutate(method = "Rmol+Rmorph", roi_shape = "box"),
    s2_row |>
      transmute(X_Coord = x_center_um, Y_Coord = y_center_um,
        box_um = side_um, method = "S2omics", roi_shape = "polygon",
        x0, y0, x1, y1, x2, y2, x3, y3),
    random_row |>
      transmute(X_Coord = x, Y_Coord = y, box_um = box_um,
        method = "Random", roi_shape = "box"))
  selected$sample_id <- sample_id
  roi_rows[[length(roi_rows) + 1L]] <- selected[, c("sample_id", "method",
    "X_Coord", "Y_Coord", "box_um", "roi_shape",
    "x0", "y0", "x1", "y1", "x2", "y2", "x3", "y3")]

  spots <- spots_all[spots_all$sample_id == sample_id, , drop = FALSE]
  morph <- morph_all[morph_all$ST == sample_id,
    c("raw_barcode", "morph_class")]
  spots$morph_class <- morph$morph_class[match(spots$barcode,
    morph$raw_barcode)]
  pathway <- read.csv(pathway_path, check.names = FALSE,
    stringsAsFactors = FALSE)
  names(pathway)[1] <- "barcode"
  pathway_names <- setdiff(names(pathway), "barcode")
  pathway_index <- match(spots$barcode, pathway$barcode)
  if (anyNA(pathway_index)) next
  pathway_matrix <- as.matrix(pathway[pathway_index, pathway_names,
    drop = FALSE])
  storage.mode(pathway_matrix) <- "double"

  valid_cell <- !is.na(spots$cell_type)
  valid_morph <- !is.na(spots$morph_class) & spots$morph_class != ""
  section_cell <- composition(spots$cell_type[valid_cell], cell_levels)
  section_morph <- composition(spots$morph_class[valid_morph], morph_levels)
  section_pathway <- colMeans(pathway_matrix, na.rm = TRUE)

  for (i in seq_len(nrow(selected))) {
    method <- selected$method[i]
    if (selected$roi_shape[i] == "polygon") {
      inside <- point_in_polygon(spots$x_um, spots$y_um,
        as.numeric(selected[i, c("x0", "x1", "x2", "x3")]),
        as.numeric(selected[i, c("y0", "y1", "y2", "y3")]))
    } else {
      roi_half <- selected$box_um[i] / 2
      inside <- abs(spots$x_um - selected$X_Coord[i]) <= roi_half &
        abs(spots$y_um - selected$Y_Coord[i]) <= roi_half
    }
    if (!any(inside)) next
    roi_cell <- composition(spots$cell_type[inside & valid_cell], cell_levels)
    roi_morph <- composition(spots$morph_class[inside & valid_morph],
      morph_levels)
    roi_pathway <- colMeans(pathway_matrix[inside, , drop = FALSE],
      na.rm = TRUE)

    component_rows[[length(component_rows) + 1L]] <- bind_rows(
      data.frame(sample_id, method, modality = "Cell type",
        component = cell_levels, section_value = section_cell,
        roi_value = roi_cell),
      data.frame(sample_id, method, modality = "Morphology",
        component = morph_levels, section_value = section_morph,
        roi_value = roi_morph),
      data.frame(sample_id, method, modality = "Pathway",
        component = pathway_names, section_value = section_pathway,
        roi_value = roi_pathway))
    metric_rows[[length(metric_rows) + 1L]] <- bind_rows(
      data.frame(sample_id, method, modality = "Cell type",
        r = safe_cor(section_cell, roi_cell), jsd = jsd(section_cell, roi_cell),
        mae = NA_real_),
      data.frame(sample_id, method, modality = "Morphology",
        r = safe_cor(section_morph, roi_morph),
        jsd = jsd(section_morph, roi_morph), mae = NA_real_),
      data.frame(sample_id, method, modality = "Pathway",
        r = safe_cor(section_pathway, roi_pathway), jsd = NA_real_,
        mae = mean(abs(section_pathway - roi_pathway), na.rm = TRUE)))
  }
}

selected_rois <- bind_rows(roi_rows)
components <- bind_rows(component_rows)
metrics <- bind_rows(metric_rows)
selected_rois$method <- factor(selected_rois$method, levels = method_order)
components$method <- factor(components$method, levels = method_order)
metrics$method <- factor(metrics$method, levels = method_order)
metrics$agreement <- ifelse(metrics$modality == "Pathway", metrics$r,
  1 - metrics$jsd / log(2))
stopifnot(n_distinct(metrics$sample_id) == 42L,
  all(table(metrics$sample_id, metrics$modality) == length(method_order)))

if (save_outputs) {
  write.csv(selected_rois, file.path(out, "selected_rois.csv"), row.names = FALSE)
  write.csv(components, file.path(out, "roi_wsi_component_values.csv"),
    row.names = FALSE)
  write.csv(metrics, file.path(out, "roi_wsi_per_sample_metrics.csv"),
    row.names = FALSE)
}

method_pairs <- combn(method_order, 2L, simplify = FALSE)
pair_labels <- vapply(method_pairs, function(pair) {
  paste(gsub("Rmol\\+Rmorph", "Joint", pair), collapse = " vs ")
}, character(1))
roi_polygon <- function(roi) {
  if (roi$roi_shape == "polygon") {
    xy <- matrix(c(roi$x0, roi$y0, roi$x1, roi$y1,
      roi$x2, roi$y2, roi$x3, roi$y3, roi$x0, roi$y0),
      ncol = 2, byrow = TRUE)
  } else {
    h <- roi$box_um / 2
    xy <- matrix(c(roi$X_Coord - h, roi$Y_Coord - h,
      roi$X_Coord + h, roi$Y_Coord - h,
      roi$X_Coord + h, roi$Y_Coord + h,
      roi$X_Coord - h, roi$Y_Coord + h,
      roi$X_Coord - h, roi$Y_Coord - h), ncol = 2, byrow = TRUE)
  }
  sf::st_sfc(sf::st_polygon(list(xy)))
}
roi_overlap <- bind_rows(lapply(split(selected_rois,
  selected_rois$sample_id), function(sample_rois) {
  bind_rows(lapply(seq_along(method_pairs), function(i) {
    pair <- method_pairs[[i]]
    roi_1 <- sample_rois[as.character(sample_rois$method) == pair[1], ]
    roi_2 <- sample_rois[as.character(sample_rois$method) == pair[2], ]
    if (nrow(roi_1) != 1L || nrow(roi_2) != 1L) return(NULL)
    polygon_1 <- roi_polygon(roi_1)
    polygon_2 <- roi_polygon(roi_2)
    intersection <- as.numeric(sf::st_area(
      suppressWarnings(sf::st_intersection(polygon_1, polygon_2))))
    if (!length(intersection)) intersection <- 0
    area_1 <- as.numeric(sf::st_area(polygon_1))
    area_2 <- as.numeric(sf::st_area(polygon_2))
    data.frame(sample_id = sample_rois$sample_id[1],
      method_pair = pair_labels[i],
      shared_area_fraction = intersection / min(area_1, area_2),
      intersection_over_union = intersection /
        (area_1 + area_2 - intersection),
      non_overlapping = intersection == 0)
  }))
}))
roi_overlap$method_pair <- factor(roi_overlap$method_pair,
  levels = pair_labels)
overlap_summary <- roi_overlap |>
  group_by(method_pair) |>
  summarise(n = n(), median_shared_area = median(shared_area_fraction),
    median_iou = median(intersection_over_union),
    n_non_overlapping = sum(non_overlapping),
    pct_non_overlapping = 100 * mean(non_overlapping), .groups = "drop")
if (save_outputs) {
  write.csv(roi_overlap, file.path(out, "roi_method_pair_overlap.csv"),
    row.names = FALSE)
  write.csv(overlap_summary,
    file.path(out, "roi_method_pair_overlap_summary.csv"), row.names = FALSE)
}

metric_summary <- metrics |>
  group_by(method, modality) |>
  summarise(n = sum(is.finite(r)), median_r = median(r, na.rm = TRUE),
    median_jsd = median(jsd, na.rm = TRUE),
    median_mae = median(mae, na.rm = TRUE),
    median_agreement = median(agreement, na.rm = TRUE), .groups = "drop")
if (save_outputs) {
  write.csv(metric_summary, file.path(out, "roi_wsi_metric_summary.csv"),
    row.names = FALSE)
}

cell_palette <- c(
  "B.cells" = "#6B8ECA", "CAFs" = "#D08A3D",
  "Cancer.Epithelial" = "#A94F5C", "Endothelial" = "#4C9A8A",
  "Myeloid" = "#789A49", "Normal.Epithelial" = "#D3B84B",
  "Plasmablasts" = "#8A6FA8", "PVL" = "#8A7662",
  "T.cells" = "#D47FA6")
morph_palette_base <- c(
  "Acellular_stroma" = "#D8C4A8", "Apocrine metaplasia" = "#8E6C8A",
  "Canal_galactophore" = "#7EA6A1", "Cellular_stroma" = "#A7C6DA",
  "Fat_tissue" = "#E8D86F", "High_TILs_stroma" = "#7B9E68",
  "In_situ" = "#BE8A60", "Microcalcification" = "#9C9C9C",
  "Nerve" = "#CCB5D8", "Tumor" = "#B85C5C", "Vessels" = "#597B9C")
morph_palette <- morph_palette_base[morph_levels]
pathway_levels <- sort(unique(components$component[
  components$modality == "Pathway"]))
pathway_palette <- setNames(hcl.colors(length(pathway_levels), "Dark 3"),
  pathway_levels)
pretty_label <- function(x) gsub("[_.]", " ", x)

font_scale <- 4
theme_cohort <- theme_classic(base_size = 12 * font_scale) +
  theme(axis.text = element_text(colour = "black", size = 9 * font_scale),
    axis.title = element_text(colour = "black", size = 10 * font_scale),
    plot.title = element_text(face = "bold", size = 12.5 * font_scale),
    plot.subtitle = element_text(size = 9.5 * font_scale, colour = "grey25"),
    plot.tag = element_text(face = "bold", size = 17 * font_scale),
    strip.text = element_text(face = "bold", size = 9.5 * font_scale),
    strip.background = element_blank(),
    legend.title = element_blank(), legend.text = element_text(size = 8 * font_scale),
    legend.key.size = grid::unit(4, "mm"),
    plot.margin = margin(5, 5, 5, 5))

scatter_panel <- function(modality, tag) {
  data <- metrics[metrics$modality == modality &
    is.finite(metrics$agreement), ]
  data$sample_index <- match(data$sample_id, sample_ids)
  summary <- metric_summary[metric_summary$modality == modality, ]
  summary$label <- sprintf("median = %.2f", summary$median_agreement)
  y_lower <- max(-1,
    floor((min(data$agreement, na.rm = TRUE) - 0.03) * 10) / 10)
  ggplot(data, aes(sample_index, agreement)) +
    geom_hline(data = summary, aes(yintercept = median_agreement),
      colour = "#2B6F9E", linewidth = 0.8) +
    geom_point(size = 2, alpha = 0.62, colour = "#3F3F3F") +
    geom_text(data = summary,
      aes(x = 1, y = 1.005, label = label), inherit.aes = FALSE,
      hjust = 0, vjust = 1, size = 3.7 * font_scale,
      colour = "grey20") +
    facet_wrap(~method, nrow = 1,
      labeller = as_labeller(c(Rmol = "Rmol", Rmorph = "Rmorph",
        `Rmol+Rmorph` = "Rmol +\nRmorph", S2omics = "S2omics",
        Random = "Random"))) +
    scale_x_continuous(limits = c(0.5, length(sample_ids) + 0.5),
      breaks = NULL, expand = c(0, 0)) +
    scale_y_continuous(limits = c(y_lower, 1.01),
      breaks = scales::breaks_pretty(n = 4),
      expand = expansion(mult = c(0.02, 0.02))) +
    labs(tag = tag, title = paste(modality, "agreement"),
      x = "Samples (n = 42)",
      y = if (modality == "Pathway") "ROI-to-whole-section Pearson r" else
        "ROI-to-whole-section concordance") + theme_cohort +
    theme(aspect.ratio = 1, legend.position = "none")
}

# Significance brackets for the box plots: two-sided paired Wilcoxon signed-rank tests between every pair of
# strategies (sections with both values), Holm-adjusted within each panel; a bracket is drawn only for pairs with
# adjusted P < 0.05 (* < 0.05, ** < 0.01, *** < 0.001). Pairs with Random are tested (and count towards the Holm
# adjustment) but not drawn.
pairwise_tests <- function(data, methods) {
  wide <- tidyr::pivot_wider(data[c("sample_id", "method", "agreement")],
    names_from = method, values_from = agreement)
  pairs <- t(combn(methods, 2))
  res <- data.frame(a = pairs[, 1], b = pairs[, 2], n = NA_integer_,
    median_difference = NA_real_, p = NA_real_)
  for (i in seq_len(nrow(res))) {
    x <- wide[[res$a[i]]]; y <- wide[[res$b[i]]]; k <- is.finite(x) & is.finite(y)
    res$n[i] <- sum(k); res$median_difference[i] <- median(x[k] - y[k])
    res$p[i] <- wilcox.test(x[k], y[k], paired = TRUE, exact = FALSE)$p.value
  }
  res$p_holm <- p.adjust(res$p, "holm")
  res
}
significance_brackets <- function(tests, methods, alpha = 0.05) {
  sig <- tests[tests$p_holm < alpha, , drop = FALSE]
  if (!nrow(sig)) return(sig)
  sig$x1 <- pmin(match(sig$a, methods), match(sig$b, methods)); sig$x2 <- pmax(match(sig$a, methods), match(sig$b, methods))
  sig <- sig[order(sig$x2 - sig$x1, sig$x1), ]
  sig$level <- 0L; used <- list()
  for (i in seq_len(nrow(sig))) {   # lowest level whose brackets do not overlap or touch this one
    lv <- 1L
    while (any(vapply(used[[as.character(lv)]] %||% list(), function(r) !(sig$x2[i] < r[1] || sig$x1[i] > r[2]), logical(1)))) lv <- lv + 1L
    sig$level[i] <- lv; used[[as.character(lv)]] <- c(used[[as.character(lv)]] %||% list(), list(c(sig$x1[i], sig$x2[i])))
  }
  sig$stars <- ifelse(sig$p_holm < .001, "***", ifelse(sig$p_holm < .01, "**", "*"))
  sig
}

box_panel <- function(modality, tag) {
  data <- metrics[metrics$modality == modality &
    is.finite(metrics$agreement), ]
  if (three_methods_only) {
    data <- data[as.character(data$method) %in%
      c("Rmol", "Rmorph", "Rmol+Rmorph"), , drop = FALSE]
    data$method <- droplevels(data$method)
  }
  # One fixed order in all three panels: Rmol + Rmorph, Rmol, Rmorph, S2omics, Random.
  box_method_order <- c("Rmol+Rmorph", "Rmol", "Rmorph", "S2omics", "Random")
  data$method <- factor(as.character(data$method), levels = box_method_order)
  data$selection_information <- factor(case_when(
    data$method == "Rmol" ~ "Gene expression",
    data$method == "Rmorph" ~ "H&E/QuPath morphology",
    data$method == "S2omics" ~ "H&E image features",
    data$method == "Rmol+Rmorph" ~ "Gene expression + H&E morphology",
    TRUE ~ "Random reference"),
    levels = c("Gene expression", "H&E/QuPath morphology",
      "H&E image features", "Gene expression + H&E morphology",
      "Random reference"))
  box_summary <- data |>
    group_by(method) |>
    summarise(median_agreement = median(agreement, na.rm = TRUE),
      .groups = "drop")
  box_summary$label <- sprintf("%.3f", box_summary$median_agreement)
  present <- box_method_order[box_method_order %in% as.character(data$method)]
  tests <- pairwise_tests(data, present)
  tests$modality <- modality
  pairwise_results[[modality]] <<- tests
  brackets <- significance_brackets(tests[tests$a != "Random" & tests$b != "Random", ], present)
  observed_min <- min(data$agreement, na.rm = TRUE)
  annotation_pad <- max(0.02, 0.12 * (1 - observed_min))
  y_lower <- max(-1, observed_min - annotation_pad)
  step <- 0.075 * (1 - y_lower)
  if (nrow(brackets)) {brackets$y <- 1 + 0.02 * (1 - y_lower) + (brackets$level - 1) * step
    brackets$tick <- brackets$y - 0.022 * (1 - y_lower)}
  y_upper <- if (nrow(brackets)) max(brackets$y) + 0.6 * step else 1.01
  label_y <- y_lower + 0.018 * (y_upper - y_lower)
  y_breaks <- pretty(c(y_lower, 1), n = 5)
  y_breaks <- y_breaks[y_breaks >= y_lower & y_breaks <= 1]
  selection_colours <- c(`Gene expression` = "#B33F4A",
    `H&E/QuPath morphology` = "#3274A1",
    `H&E image features` = "#278C82",
    `Gene expression + H&E morphology` = "#7A5195",
    `Random reference` = "#6F6F6F")
  ggplot(data, aes(method, agreement)) +
    geom_boxplot(aes(colour = selection_information,
      fill = selection_information), width = 0.58,
      outlier.shape = NA, linewidth = 0.9, alpha = 0.55) +
    geom_point(aes(colour = selection_information), size = 1.45, alpha = 0.9,
      position = position_jitter(width = 0.04, height = 0, seed = 71)) +
    geom_text(data = box_summary,
      aes(x = method, y = label_y, label = label),
      inherit.aes = FALSE, size = 2.9 * font_scale,
      fontface = "plain", colour = "black", vjust = 0) +
    (if (nrow(brackets)) list(
      geom_segment(data = brackets, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.45),
      geom_segment(data = brackets, aes(x = x1, xend = x1, y = y, yend = tick), inherit.aes = FALSE, linewidth = 0.45),
      geom_segment(data = brackets, aes(x = x2, xend = x2, y = y, yend = tick), inherit.aes = FALSE, linewidth = 0.45),
      geom_text(data = brackets, aes(x = (x1 + x2) / 2, y = y, label = stars), inherit.aes = FALSE,
        size = 3 * font_scale, vjust = 0.15, colour = "black")) else NULL) +
    scale_colour_manual(values = selection_colours,
      name = "ROI selection information") +
    scale_fill_manual(values = selection_colours, guide = "none") +
    scale_x_discrete(labels = c(Rmol = "Rmol", Rmorph = "Rmorph",
      `Rmol+Rmorph` = "Rmol +\nRmorph", S2omics = "S2omics",
      Random = "Random")) +
    scale_y_continuous(limits = c(y_lower, y_upper), breaks = y_breaks,
      expand = expansion(mult = c(0.02, 0.04))) +
    labs(tag = tag,
      title = if (modality == "Cell type") {
        "Molecular cell-type composition\n(gene expression-derived)\nROI vs whole section"
      } else if (modality == "Morphology") {
        "Morphology composition\n(H&E/QuPath-derived)\nROI vs whole section"
      } else {
        "Pathway activity\nROI vs whole section"
      },
      x = NULL, y = if (modality == "Pathway") "Pearson r" else
        "Jensen-Shannon similarity") + theme_cohort +
    theme(axis.text.x = element_text(angle = 35, hjust = 1,
      lineheight = 0.9),
      legend.position = "bottom") +
    guides(colour = guide_legend(override.aes = list(shape = 16,
      size = 10, alpha = 1, linewidth = 0)))
}

overlap_panel <- function(tag) {
  plot_data <- roi_overlap
  if (three_methods_only) {
    plot_data <- plot_data[!grepl("(^I vs|vs I$)",
      as.character(plot_data$method_pair)), , drop = FALSE]
    plot_data$method_pair <- droplevels(plot_data$method_pair)
  }
  n_zero <- sum(plot_data$non_overlapping)
  n_total <- nrow(plot_data)
  ggplot(plot_data, aes(method_pair, intersection_over_union)) +
    geom_boxplot(width = 0.45, outlier.shape = NA, fill = "white",
      linewidth = 0.5) +
    geom_point(colour = "#4C9A8A", size = 1.35, alpha = 0.75,
      position = position_jitter(width = 0.055, height = 0, seed = 91)) +
    scale_y_continuous(limits = c(0, 1),
      labels = scales::percent_format(accuracy = 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      expand = expansion(mult = c(0.01, 0.03))) +
    labs(tag = tag, title = "ROI IoU",
      subtitle = NULL,
      x = NULL, y = "IoU") + theme_cohort +
    scale_x_discrete(labels = function(x)
      gsub("Joint", "Rmol + Rmorph", x, fixed = TRUE)) +
    theme(axis.text.x = element_text(angle = 28, hjust = 1))
}

pairwise_results <- list()
A <- box_panel("Cell type", "A")
B <- box_panel("Morphology", "B")
C <- box_panel("Pathway", "C")
if (save_outputs) write.csv(do.call(rbind, pairwise_results),
  file.path(out, "roi_wsi_pairwise_wilcoxon.csv"), row.names = FALSE)
D <- overlap_panel("D")

# Filled cells mark the information used to select each ROI. Random is blank
# because it uses neither molecular nor morphology information.
information_strip_data <- tidyr::expand_grid(
  method = factor(method_order, levels = method_order),
  information = factor(c("Molecular", "Morphology"),
    levels = c("Molecular", "Morphology"))) |>
  mutate(used = case_when(
    information == "Molecular" & method %in% c("Rmol", "Rmol+Rmorph") ~ TRUE,
    information == "Morphology" & method %in%
      c("Rmorph", "Rmol+Rmorph", "S2omics") ~ TRUE,
    TRUE ~ FALSE),
    fill_group = ifelse(used, as.character(information), "Not used"),
    mark = ifelse(used, "✓", ""),
    display_method = factor(as.character(method), levels = rev(method_order)))
information_strip <- ggplot(information_strip_data,
    aes(information, display_method, fill = fill_group)) +
  geom_tile(width = 0.48, height = 0.52, colour = "grey65",
    linewidth = 0.6) +
  scale_fill_manual(values = c(Molecular = "#D97924",
    Morphology = "#2B6F9E", `Not used` = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  scale_y_discrete(labels = c(Random = "Random", S2omics = "S2omics",
    `Rmol+Rmorph` = "Rmol + Rmorph", Rmorph = "Rmorph",
    Rmol = "Rmol")) +
  labs(x = NULL, y = NULL, title = "Selection\ninformation") +
  theme_classic(base_size = 12 * font_scale) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold", colour = "black",
      size = 7.2 * font_scale, angle = 30, hjust = 0),
    axis.text.y = element_text(face = "bold", colour = "black",
      size = 8.5 * font_scale),
    plot.title = element_text(face = "bold", size = 9.5 * font_scale,
      lineheight = 0.95, margin = margin(b = 3)),
    plot.margin = margin(0, 0, 0, 0))

# One aligned plot for all three agreement outcomes. Faceting keeps method rows
# perfectly registered and avoids the gaps introduced by separate plot objects.
agreement_data <- metrics[is.finite(metrics$agreement), , drop = FALSE]
agreement_data$display_method <- factor(as.character(agreement_data$method),
  levels = rev(method_order))
agreement_data$display_modality <- factor(agreement_data$modality,
  levels = c("Cell type", "Morphology", "Pathway"),
  labels = c("A  Gene expression-derived cell types\nJensen-Shannon similarity",
    "B  H&E/QuPath-derived morphology\nJensen-Shannon similarity",
    "C  Pathway activity\nPearson r"))

agreement_axis <- bind_rows(lapply(c("Cell type", "Morphology", "Pathway"),
  function(modality_name) {
    values <- agreement_data$agreement[
      agreement_data$modality == modality_name]
    lower <- floor(min(values, na.rm = TRUE) * 100) / 100 - 0.01
    upper <- if (modality_name == "Pathway") 1.001 else 1.01
    data.frame(modality = modality_name, x_lower = lower, x_upper = upper)
  }))
agreement_axis$display_modality <- factor(agreement_axis$modality,
  levels = c("Cell type", "Morphology", "Pathway"),
  labels = levels(agreement_data$display_modality))

agreement_medians <- agreement_data |>
  group_by(display_modality, display_method, method) |>
  summarise(median_agreement = median(agreement, na.rm = TRUE),
    .groups = "drop") |>
  left_join(agreement_axis[, c("display_modality", "x_lower", "x_upper")],
    by = "display_modality") |>
  mutate(label = sprintf("%.3f", median_agreement),
    label_x = x_lower + 0.012 * (x_upper - x_lower))

agreement_matrix <- ggplot(agreement_data,
    aes(agreement, display_method)) +
  geom_blank(data = agreement_axis,
    aes(x = x_lower, y = factor("Random", levels = rev(method_order))),
    inherit.aes = FALSE) +
  geom_blank(data = agreement_axis,
    aes(x = x_upper, y = factor("Rmol", levels = rev(method_order))),
    inherit.aes = FALSE) +
  geom_boxplot(aes(group = display_method), orientation = "y",
    width = 0.54, outlier.shape = NA, fill = "white", linewidth = 0.5) +
  geom_point(aes(colour = method), size = 1.35, alpha = 0.72,
    position = position_jitter(width = 0, height = 0.055, seed = 71)) +
  geom_text(data = agreement_medians,
    aes(x = label_x, y = display_method, label = label),
    inherit.aes = FALSE, hjust = 0, size = 2.75 * font_scale,
    colour = "grey15") +
  facet_grid(. ~ display_modality, scales = "free_x") +
  scale_colour_manual(values = method_colours, guide = "none") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
    expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_discrete(limits = rev(method_order)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12 * font_scale) +
  theme(axis.text.x = element_text(colour = "black", size = 8 * font_scale),
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 10.5 * font_scale,
      hjust = 0, lineheight = 0.95, margin = margin(b = 5)),
    panel.spacing.x = grid::unit(1.5, "mm"),
    plot.margin = margin(0, 0, 0, 0))

cohort_annotation <- plot_annotation(
  title = if (three_methods_only)
    "Cohort-wide ROI representation and spatial overlap" else
    "Cohort-wide representation of whole-slide profiles",
  subtitle = NULL,
  theme = theme(plot.title = element_text(face = "bold", size = 16 * font_scale),
    plot.subtitle = element_text(size = 9.5 * font_scale)))

boxplot_row <- (A | B | C) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
figure_abc <- boxplot_row + cohort_annotation
figure <- boxplot_row / D +
  plot_layout(heights = c(1, 0.82)) + cohort_annotation

figure_width <- 36
figure_height <- 27
if (save_outputs) {
  saveRDS(figure, file.path(out,
    "supp_result3_cohort_roi_wsi_correlations.rds"))
  ggsave(file.path(out, "supp_result3_cohort_roi_wsi_correlations.png"),
    figure, width = figure_width, height = figure_height, dpi = 120,
    bg = "white", limitsize = FALSE)
  message("Saved cohort ROI-to-whole-section correlations to: ", out)
}
