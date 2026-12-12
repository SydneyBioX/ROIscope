#!/bin/bash
# ROI-size sensitivity: grids in 3 parallel processes (per-section cached), then combine + checks, then IMPRESS response models.
cd "$(dirname "$0")/.." && mkdir -p logs
Rscript sensitivity/roi_size_grids.R xenium_ilc > logs/rs_xenium_ilc.txt 2>&1 &
Rscript sensitivity/roi_size_grids.R impress1 > logs/rs_impress1.txt 2>&1 &
Rscript sensitivity/roi_size_grids.R impress2 > logs/rs_impress2.txt 2>&1 &
wait
Rscript sensitivity/roi_size_grids.R combine > logs/rs_combine.txt 2>&1 || exit 1
Rscript sensitivity/roi_size_response.R > logs/rs_response.txt 2>&1 || exit 1
Rscript sensitivity/roi_size_common_patients.R > logs/rs_common.txt 2>&1
