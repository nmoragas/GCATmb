#!/bin/bash
#SBATCH -J gcat_12_es
#SBATCH -p odap
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 24:00:00
#SBATCH -o audit/out/12_enterosignatures_%j.log
# fixed hash seed: cvanmf genus matching iterates over sets
cd /home/h501uvma/prj/GCATmb
export PYTHONHASHSEED=0 OMP_NUM_THREADS=16
.venv/bin/python audit/12_enterosignatures.py
