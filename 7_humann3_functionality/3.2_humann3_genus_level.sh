#!/bin/bash

#SBATCH --job-name=hum_genus_level
#SBATCH --mem=800G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=15
#SBATCH --output=genus_level.txt
#SBATCH --error=genus_level.txt
#SBATCH --chdir=.
##SBATCH --array=1-5%5


## srun --pty bash
## cd /mnt/scratch/47813243S




# cridar moduls:
#----------------------------------
module load apps/java 
module load apps/bowtie2/2.5.4
module load apps/samtools/1.21
module load apps/bbmap/39.12

module load apps/humann/3.9
#conda install -c bioconda metaphlan



#mkdir -p temp/1_human_remove/nohuman/concat

############################
## 3_humann3
###########################



# Definir directoris bd
#---------------------------------

#nucleotide_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/chocophlan#/"
#protein_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/uniref90/"
#metaphlan_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/metaphlan/"


# Fitxer d'entrada i carpeta de sortida

# AGREGAR MOSTRES PER GENERE:
humann_genefamilies_genus_level --input GCATmb_1300_genefamilie-cpm.tsv --output GCATmb_1300_genefamilies-cpm_genus_level.tsv
  



