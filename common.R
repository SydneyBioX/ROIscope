# Shared style for all figures: Nature print sizes, all text 6 pt Arial.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

font <- "Arial"
update_geom_defaults("text", list(family = font))
# cowplot lays out each panel on an off-screen device; use one that has Arial,
# so text is measured as it is drawn
cowplot::set_null_device("agg")

method_colours <- c("Whole section" = "#2166AC", Rmol = "#1B7837",
                    S2omics = "#D97924", Random = "#666666")
methods <- c("Rmol", "S2omics", "Random")

# geom_text() sizes are in mm; this converts from points
pt <- function(x) x / .pt

theme_paper <- function() {
  theme_classic(base_size = 6, base_family = font) +
    theme(
      line = element_line(linewidth = 0.25),
      axis.line = element_line(linewidth = 0.25),
      axis.ticks = element_line(linewidth = 0.25, colour = "black"),
      axis.ticks.length = unit(0.8, "mm"),
      axis.text = element_text(size = 6, colour = "black"),
      axis.title = element_text(size = 6),
      strip.background = element_blank(),
      strip.text = element_text(size = 6, face = "bold", margin = margin(b = 1)),
      legend.text = element_text(size = 6),
      legend.title = element_text(size = 6),
      legend.key.size = unit(2.4, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      plot.title = element_text(size = 6, face = "bold", hjust = 0.5),
      plot.tag = element_text(size = 8, face = "bold"),
      plot.margin = margin(2, 2, 2, 2)
    )
}

angled_x <- function(angle = 35) {
  theme(axis.text.x = element_text(angle = angle, hjust = 1, vjust = 1))
}

# Paired two-sided Wilcoxon tests of Rmol against S2omics and Random, on the
# mean value per unit, BH-adjusted over the two comparisons.
paired_tests <- function(unit, method, value) {
  d <- aggregate(value ~ unit + method, data.frame(unit, method, value), mean)
  ref <- d[d$method == "Rmol", c("unit", "value")]
  out <- do.call(rbind, lapply(c("S2omics", "Random"), function(m) {
    z <- merge(ref, d[d$method == m, c("unit", "value")], by = "unit")
    data.frame(comparator = m, n = nrow(z),
               p = suppressWarnings(wilcox.test(z$value.x, z$value.y,
                                                paired = TRUE)$p.value))
  }))
  out$p_adj <- p.adjust(out$p, "BH")
  out
}

stars <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}

# Brackets from Rmol (x = 1) to S2omics (x = 2) and Random (x = 3).
brackets <- function(tests, top, span) {
  tests$x_end <- match(tests$comparator, methods)
  tests$y <- top + span * ifelse(tests$comparator == "S2omics", 0.12, 0.42)
  tests$tick <- tests$y - span * 0.04
  tests$label <- stars(tests$p_adj)
  list(
    geom_segment(data = tests, aes(x = 1, xend = x_end, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.2),
    geom_segment(data = tests, aes(x = 1, xend = 1, y = tick, yend = y),
                 inherit.aes = FALSE, linewidth = 0.2),
    geom_segment(data = tests, aes(x = x_end, xend = x_end, y = tick, yend = y),
                 inherit.aes = FALSE, linewidth = 0.2),
    geom_text(data = tests, aes(x = (1 + x_end) / 2, y = y, label = label),
              inherit.aes = FALSE, vjust = ifelse(tests$label == "ns", -0.3, 0.3),
              size = pt(ifelse(tests$label == "ns", 6, 7)))
  )
}

read_data <- function(fig, file) {
  read.csv(file.path("data", fig, file), check.names = FALSE)
}
