#!/bin/bash
# Random comparator with 20 draws per section: windows + composition + IMPRESS features (3 parallel processes), then response models.
cd "$(dirname "$0")/.." && mkdir -p logs
Rscript sensitivity/random_draws.R xenium_ilc > logs/rd_xenium_ilc.txt 2>&1 &
Rscript sensitivity/random_draws.R impress1 > logs/rd_impress1.txt 2>&1 &
Rscript sensitivity/random_draws.R impress2 > logs/rd_impress2.txt 2>&1 &
wait
Rscript sensitivity/random_draws.R combine > logs/rd_combine.txt 2>&1 || exit 1
Rscript sensitivity/random_draws_response.R > logs/rd_response.txt 2>&1
