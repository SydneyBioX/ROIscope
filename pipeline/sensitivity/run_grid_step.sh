#!/bin/bash
# Grid-step sensitivity: grids in 3 parallel processes (per-section cached), then combine + checks, then IMPRESS response models.
cd "$(dirname "$0")/.." && mkdir -p logs
Rscript sensitivity/grid_step_grids.R xenium_ilc > logs/gs_xenium_ilc.txt 2>&1 &
Rscript sensitivity/grid_step_grids.R impress1 > logs/gs_impress1.txt 2>&1 &
Rscript sensitivity/grid_step_grids.R impress2 > logs/gs_impress2.txt 2>&1 &
wait
Rscript sensitivity/grid_step_grids.R combine > logs/gs_combine.txt 2>&1 || exit 1
Rscript sensitivity/grid_step_response.R > logs/gs_response.txt 2>&1 || exit 1
Rscript sensitivity/grid_step_common_patients.R > logs/gs_common.txt 2>&1
