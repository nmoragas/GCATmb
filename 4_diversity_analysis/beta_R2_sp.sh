#!/bin/bash
#SBATCH --job-name=beta_GCAT           # Nom del treball
#SBATCH --mem=200G                 # Mem?ria sol?licitada (150 GB)
#SBATCH --cpus-per-task=3
#SBATCH --output=beta_GCAT.txt         # Fitxer de sortida
#SBATCH --error=beta_GCAT.txt           # Redirigeix els errors al mateix fitxer que la sortida
#SBATCH --chdir=.                  # Executar el treball al directori actual

module load apps/R/4.5.1


Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/beta_R2_sp.R
