# ROIscope

The ROIscope R package and the code behind the analyses and figures of the paper.

```
ROIscope/            the R package
pipeline/            analyses: processed datasets -> results
analysis/            one export script per figure: results -> data/
fig2.qmd ... fig5.qmd, supp1.qmd ... supp12.qmd
                     one notebook per figure
common.R             figure style shared by the notebooks
gene_programs.csv    the 16 gene programs (program, gene), as in gene_programs()
data/                the tables plotted in each figure, and the coordinates
                     of every ROI analysed (data/rois/)
```

## The package

```r
remotes::install_github("SydneyBioX/ROIscope", subdir = "ROIscope")

library(ROIscope)
cells <- example_section() # x, y (µm), cell_type
roiscope(cells, "Rmol")$roi
```

See [ROIscope/README.md](ROIscope/README.md).

## The figures

Needs R, [Quarto](https://quarto.org), the Arial font and these R packages:

```r
install.packages(c("ggplot2", "patchwork", "cowplot", "scales", "scattermore",
                   "ggrepel", "pROC", "ragg", "viridisLite", "png", "survival"))
```

Then, from this folder:

```sh
quarto render fig2.qmd
```

This writes `fig2.html`, with the code and every panel of the figure at its
print size. The notebooks read only `data/`; they do not need the package or
the raw datasets.

Tested with R 4.5.1 and Quarto 1.7 on macOS.

## The analyses

`pipeline/` holds the scripts that produced the results: candidate windows
and ROI selection, the S2omics and random comparators, cell-type and subtype
classification, the response models in IMPRESS and TransNEO, and the
sensitivity analyses. `pipeline/README.md` lists the input data, the order of
the steps and their run times; `pipeline/run_all.sh` runs them all.

The scripts in `analysis/` read the pipeline's results and write the tables in
`data/`, one script per figure. Both folders find the data through
`ROISCOPE_DATA`:

```sh
export ROISCOPE_DATA=/path/to/data
cd analysis
Rscript fig2_export.R
Rscript 00_check_package.R # compares the package's ROIs with the paper's
```

The datasets are public (see Data availability in the paper); the GHIST+
predictions and S2omics ROIs are generated from them as described in the
Methods.

## Licence

MIT (see `LICENSE`).
