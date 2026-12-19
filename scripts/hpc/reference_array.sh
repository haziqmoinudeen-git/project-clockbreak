#!/bin/bash
#$ -cwd
#$ -t 1-8
#$ -l h_rt=24:00:00
#$ -l mem=6G
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 BOUNDARY_GA=${BOUNDARY_GA:-4.54}
i=$((SGE_TASK_ID-1))
python src/direct_sampler.py "$((2+i/4))" "$((i%4))" 1 "${STEPS:-100000}"
