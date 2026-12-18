#!/bin/bash
#$ -cwd
#$ -S /bin/bash
#$ -N raref_sp_gen_gam_ph
#$ -l mf=150G
#$ -j y
#$ -o raref_curves.txt

module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/3_diversity_analysis/0_rarefaction/gcat_raref_curves.R
