# Folder that holds the input data and receives the analysis outputs
# (results_1_to_5/, github/local_data/, xenium/, ILC/, impress/, transneo/).
# Set ROISCOPE_DATA to point elsewhere; by default it is the folder that
# contains submission_package/. Run every script from this folder (pipeline/).
data_root <- normalizePath(Sys.getenv("ROISCOPE_DATA", "../.."), mustWork = TRUE)

# Outputs saved before the objectives took the names used in the paper (W, Wcell,
# Wmorph, B, I, F, WSI, S2Omics, wsi_*) are read through new_names(). It renames columns,
# list and dimension names, and the values of the method, objective and region columns.
# Outputs written by these scripts already use the new names and pass unchanged.
rename_objectives <- function(v) {
  old <- c(W = "Rmol", Wcell = "Rmol", Wmorph = "Rmorph", B = "Bmol", I = "Imol",
           F = "Amol", WSI = "whole_section", S2Omics = "S2omics")
  out <- vapply(strsplit(as.character(v), "+", fixed = TRUE), function(p) {
    p <- sub("^F([_(])", "Amol\\1", p)
    p <- sub("^wsi_", "section_", p)
    p <- sub("_wsi$", "_whole_section", p)
    hit <- p %in% names(old)
    p[hit] <- old[p[hit]]
    paste(p, collapse = "+")
  }, "", USE.NAMES = FALSE)
  out[is.na(v)] <- NA
  out
}

new_names <- function(x, cols = c("method", "objective", "strategy", "selection",
                                     "region", "comparator")) {
  if (is.data.frame(x)) {
    names(x) <- rename_objectives(names(x))
    x <- x[, !duplicated(names(x)), drop = FALSE]
    for (k in intersect(cols, names(x))) {
      if (is.factor(x[[k]])) levels(x[[k]]) <- rename_objectives(levels(x[[k]]))
      else if (is.character(x[[k]])) x[[k]] <- rename_objectives(x[[k]])
    }
  } else if (!is.null(dim(x))) {
    dimnames(x) <- lapply(dimnames(x), function(d) if (is.null(d)) d else rename_objectives(d))
  } else if (!is.null(names(x))) {
    names(x) <- rename_objectives(names(x))
  }
  x
}
