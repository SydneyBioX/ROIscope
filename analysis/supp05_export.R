# Write the figure-ready data for Supplementary Fig. 5: cell-type classification
# from the three highest-ranked Rmol windows in the 12 BCxenium sections
# (result2_top3_rmol_all_sections.R).
#   a  cells of each section (50,000 sampled per section) and the three windows
#   b  balanced accuracy per window, mean of 20 random-forest repetitions

source("paths.R")
r2 <- file.path(data_root, "results_1_to_5/result2")
out <- "../data/supp5"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

win <- read.csv(file.path(r2, "top3_rmol_windows_all_sections.csv"))
acc <- read.csv(file.path(r2, "top3_rmol_balanced_accuracy_all_sections.csv"))
m <- aggregate(balanced_accuracy ~ section + rank + cells_in_window,
               data.frame(section = acc$sample_id, rank = acc$rank, cells_in_window = acc$n_in,
                          balanced_accuracy = acc$balanced_accuracy), mean)
w <- data.frame(section = win$sample_id, rank = win$rank, x_um = win$X_Coord, y_um = win$Y_Coord,
                size_um = 1000)
write.csv(merge(w, m, by = c("section", "rank")), file.path(out, "supp5_windows.csv"),
          row.names = FALSE)

cells <- readRDS(file.path(r2, "top3_rmol_cells_all_sections.rds"))
set.seed(4)
keep <- unlist(lapply(split(seq_len(nrow(cells)), cells$sample_id),
                      function(i) if (length(i) > 50000) sample(i, 50000) else i))
cells <- cells[sort(keep), ]
write.csv(data.frame(section = cells$sample_id, x_um = round(cells$x, 1), y_um = round(cells$y, 1),
                     cell_type = cells$type),
          gzfile(file.path(out, "supp5a_cells.csv.gz")), row.names = FALSE)
cat("Supplementary Fig. 5 data written to", out, "\n")
