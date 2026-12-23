# ROIscope

ROIscope selects a region of interest (ROI) for spatial profiling according to
the question being asked. It scans fixed-size windows across a tissue section
and scores each one on objectives you choose:

| Objective | Selects the window with |
|---|---|
| `D` | the most cells or spots |
| `Rmol` | cell-type composition closest to the whole section |
| `Rmorph` | morphology composition closest to the whole section |
| `Bmol` | many cell types in even proportions |
| `Imol` | pathway activities that vary independently |
| `Amol` | the highest activity of a chosen pathway |

Input can be measured spatial expression (Xenium, Visium, ...) or expression
predicted from H&E.

## Which objective should I use?

Start from your question, and decide before looking at your outcome:

| I want a region that… | Use |
|---|---|
| looks like the whole section | `"Rmol"` |
| looks like the whole section in both cell types and H&E morphology | `c("Rmol", "Rmorph")` |
| shows many pathways varying independently, e.g. to tell groups apart | `"Imol"` |
| is high in one pathway I care about | `"Amol"` with that `pathway` |
| contains many cell types in even numbers | `"Bmol"` |
| contains as many cells as possible | `"D"` |

Not sure? Use `"Rmol"`. Choose the pathway from your question, not by trying
several against your outcome. The vignette explains each choice and walks
through a full example:

```r
remotes::install_github("SydneyBioX/ROIscope", subdir = "ROIscope",
                        build_vignettes = TRUE)
vignette("ROIscope")
```

## System requirements

R >= 4.1 on any operating system; no compiler or special hardware. The pathway
objectives also need the Bioconductor package AUCell. Tested with R 4.5.1 and
AUCell 1.30.1 on macOS 26 (Apple M4 Pro, 24 GB).

## Installation

```r
# install.packages("remotes")
remotes::install_github("SydneyBioX/ROIscope", subdir = "ROIscope")

# for pathway objectives
# install.packages("BiocManager"); BiocManager::install("AUCell")
```

Installation takes a few seconds.

## Demo

```r
library(ROIscope)
cells <- example_section() # simulated 4 x 3 mm section: x, y (µm), cell_type
fit <- roiscope(cells, "Rmol")
fit$roi
#>          x        y coverage eligible   D         Rmol     Bmol objective
#> 1 2400.802 1600.319        1     TRUE 415 -0.005311595 1.026029      Rmol
#>   distance_to_ideal
#> 1                 0

roiscope(cells, c("Rmol", "Bmol"))$roi[, c("x", "y", "objective")] # combined
#>          x        y objective
#> 1 2600.802 600.3193 Rmol+Bmol
```

`fit$roi` is the centre of the selected 1-mm window and its scores;
`fit$windows` holds all 600 candidate windows. The demo runs in under a second.

## Use on your own data

`cells` needs one row per cell or spot with its coordinates in µm and a cell
type. For the pathway objectives, score the gene programs first:

```r
pw <- pathway_scores(counts) # genes x cells, columns in the order of `cells`
roiscope(cells, "Amol", pathway = "metabolism", pathways = pw)$roi
```

`morph` adds the morphology objective (`Rmorph`), and `mask` restricts the
windows to tissue (`tissue_mask()`, `visium_mask()`); see `?roiscope`. On a
Xenium section of 278,000 cells, scoring all windows took 1 s and the pathway
scores 28 s (4 cores).

## Settings used in the paper

1 x 1-mm windows on a 100-µm grid (`box_um = 1000`, `step_um = 100`), at
least 30 cells or spots per window (`min_units = 30`), windows fully inside a
tissue mask from `tissue_mask()` (Xenium, H&E-predicted data) or
`visium_mask()` (Visium). Pathway activities are AUCell scores of the 16 gene
programs in `gene_programs()`, curated by hand from Gene Ontology biological
processes and CellChat (also listed in `gene_programs.csv` at the top of the
repository).

## Citation

Lee E, Kim D, Zhang A, Yang P, Yang J. Molecularly informed region selection
for spatial profiling. (2026).
