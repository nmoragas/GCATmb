#!/bin/bash
#$ -cwd
#$ -S /bin/bash
#$ -N ab_genus
#$ -l mf=150G
#$ -j y
#$ -o log_ab_genus.txt

module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/beta_alfa_sp_binomial.R
