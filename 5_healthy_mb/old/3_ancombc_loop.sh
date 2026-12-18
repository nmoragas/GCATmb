#!/bin/bash

#$ -cwd
#$ -S /bin/bash
#$ -pe smp 8
#$ -l mf=28G
#$ -N ancomb_loop
#$ -e log_ancomb_loop_0.txt
#$ -o log_ancomb_loop_0.txt


module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/5_healthy_mb/3_ancombc_loop.R

