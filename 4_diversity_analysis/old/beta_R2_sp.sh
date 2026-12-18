#!/bin/bash
#$ -cwd
#$ -S /bin/bash
#$ -N beta_sp
#$ -l mf=150G
#$ -j y
#$ -o log_beta_sp_BEC.txt

module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/beta_R2_sp.R
