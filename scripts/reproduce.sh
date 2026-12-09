#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
py="${PYTHON:-python}"
num="${NUMBERING_PYTHON:-$py}"
 "$num" scripts/verify_numbering_environment.py
"$py" scripts/01_fetch_flab.py
"$num" scripts/02_number_chains.py
"$py" scripts/03_assay_relationships.py
# Four disjoint assay shards or use CV_PART unset and run 04_baselines_cv.py once.
pids=()
for i in 0 1 2 3; do
  CV_PART="$i/4" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$py" scripts/04_baselines_cv.py > "cv_part_$i.log" 2>&1 &
  pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
"$py" scripts/06_merge_cv_parts.py
"$py" scripts/05_cross_study.py
"$py" scripts/07_figures.py
"$py" -m pytest -q tests
