#!/usr/bin/env bash
# Region-level DAR on the PEAK matrix (1,660,766 peaks), MAST + ngeneson,
# freq_expressed 0.01, max_cells 20000 -- same model/params as the
# dmr_region_freq0.01_20k run, but on peaks instead of DMRs.
#
# Input: subset/{REGION}_20k_counts.h5ad  (X = raw counts, obs$total_counts)
#        prepared by tmp_prep_peak_counts.py from subset/{REGION}_20k.h5ad
set -euo pipefail
cd /home/junyichen/code/scmmd

OUT=/data2st1/junyi/output/atac1112/dar/region_peak_f01_20k
mkdir -p "$OUT"
R=/home/junyichen/anaconda3/envs/r_env/bin/Rscript

for REG in PFC AMY HIP; do
  nohup "$R" 11darmast_dmr_cums.R \
    --input   "/data2st1/junyi/output/atac1112/subset/${REG}_20k_counts.h5ad" \
    --output  "$OUT" \
    --group_by Region \
    --compare_by Condition \
    --group1 MW --group2 MC \
    --freq_expressed 0.01 \
    --max_cells 20000 \
    --subsample_threshold 25000 \
    --min_cells_peak 10 \
    --chunk_size 2000 \
    --ncores 96 \
    --scale_factor 100000 \
    --prefix region_peak_f01_20k \
    > "$OUT/run_${REG}.log" 2>&1 &
  echo "started $REG pid $!"
done
wait
echo ALL_DONE
