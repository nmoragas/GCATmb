#!/bin/bash

#$ -cwd
#$ -S /bin/bash
#$ -N glom_phylum
#$ -l mf=150G
#$ -j y
#$ -o GCAT_tax_glom_phylum.txt

module load apps/R-4.1.2
Rscript gcat_taxglom_phylum.R