#!/bin/bash

#SBATCH --job-name=estratif
#SBATCH --mem=800G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=15
#SBATCH --output=go_estrat.txt
#SBATCH --error=go_estrat.txt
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


# 1 Execució de HUMAnN amb les bases de dades definides
# -----------------------------------------------------------


  # Llista els fitxers .fq i selecciona el corresponent
## FILES=(*.fq)


# Llegeix cada línia de llistat.txt dins de l’array FILES
#mapfile -t FILES < /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/llistat.txt

# Agafa la mostra corresponent al SLURM_ARRAY_TASK_ID
#F=${FILES[$SLURM_ARRAY_TASK_ID]}



# FILES=/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/llistat.txt
# F=$(sed "${SLURM_ARRAY_TASK_ID}q;d" $FILES | cut -d ' ' -f1)
# 
# 
# # Executa HUMAnN
# humann --input "./$F" \
#   --nucleotide-database /mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/chocophlan/ \
#   --protein-database /mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/uniref90/ \
#   --bowtie2 /share/apps/common/bowtie2/2.5.4/bin/bowtie2 \
#   --metaphlan-options "--bowtie2db /mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/metaphlan/" \
#   --output /mnt/scratch/47813243S/temp/hummann3
  


# 2 unir mostres
# -----------------------------------------------------------

# fer correr des de: /mnt/nas-0/scratch/47813243S/temp/


# GENEFAMILIES
# humann_join_tables -i hummann3 -o /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/GCATmb_1300_genefamilies.tsv --file_name genefamilies


# pathabundance.tsv
#humann_join_tables -i hummann3 -o /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/GCATmb_1300_pathabundance.tsv --file_name pathabundance

# pathcoverage
# humann_join_tables -i hummann3 -o /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/GCATmb_1300_pathcoverage.tsv --file_name pathcoverage

# 3 normalitzar
# -----------------------------------------------------------

#humann_renorm_table --input GCATmb_1300_genefamilies.tsv --output GCATmb_1300_genefamilie-cpm.tsv --units cpm
#humann_renorm_table --input GCATmb_1300_pathabundance.tsv --output GCATmb_1300_pathabundance-cpm.tsv --units cpm


# 4 Regrouping genes to other functional categories.
# -----------------------------------------------------------

# Reagrupar UniRef en diferents entitats biologiques.
# Basic usage: $ humann_regroup_table --input $TABLE --groups $GROUPS --output $TABLE2
# $TABLE = gene/pathway table (tsv format)
# $GROUPS = options for regrouping table features (ex. uniref50 to metacyc reaction)
# $TABLE2 = regrouped gene/pathway table
# Run with -h to see additional command line options


# humann_databases --download utility_mapping full $DIR



#humann_regroup_table --input GCATmb_1300_genefamilie-cpm.tsv \
#   --output GCATmb_1300_genefamilies-cpm-rxn.tsv --groups uniref90_rxn

#humann_regroup_table --input GCATmb_1300_genefamilie-cpm.tsv --output GCATmb_1300_genefamilies-cpm-go.tsv --custom /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/humann_rename_database/full_mapping_v201901b/map_go_uniref90.tsv
   
#humann_regroup_table --input GCATmb_1300_genefamilie-cpm.tsv --output GCATmb_1300_genefamilies-cpm-ko.tsv --custom /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/humann_rename_database/full_mapping_v201901b/map_ko_uniref90.tsv





# 5 Rename categories:
# -----------------------------------------------------------
 #posar noms humans més llegibles als grups 
 
# go
# humann_rename_table --input GCATmb_1300_genefamilies-cpm-go.tsv --names go --output GCATmb_1300_genefamilies-cpm-go_named.tsv 
# humann_rename_table --input GCATmb_1300_genefamilies-cpm-go.tsv --output GCATmb_1300_genefamilies-cpm-go_named_downl.tsv --custom /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/humann_rename_database/full_mapping_v201901b/map_go_name.tsv

# ko
# humann_rename_table --input GCATmb_1300_genefamilies-cpm-ko.tsv --names kegg-orthology --output GCATmb_1300_genefamilies-cpm-ko_named_orth.tsv
#humann_rename_table --input GCATmb_1300_genefamilies-cpm-ko.tsv --output GCATmb_1300_genefamilies-cpm-ko_named_orth_downl.tsv --custom /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/humann_rename_database/full_mapping_v201901b/map_ko_uniref90.tsv



 # -n {kegg-orthology,kegg-pathway,kegg-module,ec,metacyc-rxn,metacyc-pwy,pfam,eggnog,go,infogo1000,uniref50},
 
 
 
 
 
# 6 Estratificar funcions:
# ----------------------------------------------------------- 
 
 #humann_split_stratified_table --input GCATmb_1300_genefamilies_cpm_go_named.tsv --output GCATmb_1300_genefamilies_cpm_go_named_estrat.tsv
 
 
  humann_split_stratified_table --input GCATmb_1300_genefamilies_cpm_ko_named_orth.tsv --output GCATmb_1300_genefamilies_cpm_ko_named_orth_estrat.tsv
 
 
 
##################### no apicat:

# afegir grup?  pasar a r?

# 

#humann_barplot --input proba5_genefamilie-cpm.tsv --focal-metadata STSite --last-metadata STSite \
 #   --output plot1.png --focal-feature METSYN-PWY 




#humann_barplot \
#  --input proba5_genefamilies-rxn-cpm.tsv \
 # --output plot1.png \
  #--focal-feature 1-ACYLGLYCEROL-3-P-ACYLTRANSFER-RXN


