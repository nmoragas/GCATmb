#!/bin/bash

#$ -cwd
#$ -S /bin/bash
#$ -N glom_family
#$ -l mf=150G
#$ -j y
#$ -o GCAT_tax_glom_family.txt

module load apps/R-4.1.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/4_tax_glom/gcat_taxglom_family.R
