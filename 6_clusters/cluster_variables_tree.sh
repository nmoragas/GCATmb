#!/bin/bash
#SBATCH --job-name=var_tre_sel          # Nom del treball
#SBATCH --mem=360G                 # Mem?ria sol?licitada (150 GB)
#SBATCH --output=var_tree_sel2.txt         # Fitxer de sortida
#SBATCH --error=var_tree_sel2.txt           # Redirigeix els errors al mateix fitxer que la sortida
#SBATCH --chdir=.                  # Executar el treball al directori actual

module load apps/R/4.4.2
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/cluster_variables_tree.R
