#!/bin/bash

#$ -cwd
#$ -S /bin/bash
#$ -N psraref_genus
#$ -l mf=350G
#$ -j y
#$ -o log_ps_rarefied_BEC_genus.txt

module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction/GCAT_rarefied_ps_genus.R
