# Write the figure-ready data for Supplementary Fig. 3: the share of the section
# inside each 1-mm ROI. Rmol, S2omics and random ROIs are those of Fig. 2
# (result2_fig2c_roi_units.csv); Data_ILC adds the Imol, Rmorph and Rmol + Rmorph
# ROIs of Figs 3 and 4, and IMPRESS the Amol ROIs of Fig. 5.

source("paths.R")
root <- data_root
main <- file.path(root, "results_1_to_5")
out <- "../data/supp3"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Fig. 2 ROIs, as in Fig. 2c
f2 <- new_names(read.csv(file.path(main, "result2", "result2_fig2c_roi_units.csv")))
f2 <- data.frame(dataset = sub("^ILC$", "Data_ILC", f2$dataset),
                 strategy = f2$region,
                 section = f2$sample_id, share = f2$pct / 100)

# Data_ILC ROIs of Figs 3 and 4 (spots), against all spots of the section
a4 <- new_names(read.csv(file.path(main, "result4", "masked_roi_pseudobulk_audit.csv")))
spots <- read.csv(file.path(root, "ILC/ilc_data/bc_spots_um.csv"))
total <- table(spots$sample_id)
a4 <- a4[a4$method %in% c("Imol", "Rmorph", "Rmol+Rmorph"), ]
ilc <- data.frame(dataset = "Data_ILC",
                  strategy = sub("+", " + ", a4$method, fixed = TRUE),
                  section = a4$sample_id, share = a4$n_spots / as.numeric(total[a4$sample_id]))

# IMPRESS Amol ROIs of Fig. 5 (cells), against all cells of the section
a5 <- new_names(read.csv(file.path(main, "result5", "pcr_de_upset_pathways",
                                   "current_nine_method_pseudobulk_audit.csv")))
a5 <- a5[a5$included, ]
whole <- a5[a5$method == "whole_section", ]
pathways <- c(proliferation = "proliferation", immune = "immune", migration = "migration",
              cell_adhesion = "cell adhesion", inflammation = "inflammation",
              metabolism = "metabolism")
a5 <- a5[a5$method %in% names(pathways), ]
imp <- data.frame(dataset = "IMPRESS", strategy = paste0("Amol (", pathways[a5$method], ")"),
                  section = a5$sid,
                  share = a5$n_cells / whole$n_cells[match(a5$sid, whole$sid)])

write.csv(rbind(f2, ilc, imp), file.path(out, "supp3_roi_share.csv"), row.names = FALSE)
cat("Supplementary Fig. 3 data written to", out, "\n")
