#!/bin/bash

#SBATCH --job-name=humann3_pip
#SBATCH --mem=40G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=humann3_%A_%a.out
#SBATCH --error=humann3_%A_%a.err
#SBATCH --chdir=.
#SBATCH --array=1-2%2



## srun --pty bash
## cd /mnt/scratch/47813243S



# cridar moduls:
#----------------------------------
module load apps/java 
module load apps/bowtie2/2.5.4
module load apps/samtools/1.21
module load apps/bbmap/39.12

#module load apps/humann3
#conda install -c bioconda metaphlan


# Definició de rutes de les dades:
#------------------------------------
n=1300  #n mostres
raw="/mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/"
quality=20
set -e




# Definició rutes 
# No tocar:
#---------------------------------------------

#mkdir -p temp/1_human_remove/human
#mkdir -p temp/1_human_remove/nohuman
temp1=./temp/1_human_remove/human
out1=./temp/1_human_remove/nohuman


############################
## 1_human_remove
###########################


## 1.1_generacio_list_fw_rv.txt
#################################################################################



#if [ ! -e "temp/1_human_remove/1_list_forward_sg.txt" ]; then
#  find "$raw" -type f -name "*_1.*" -exec realpath {} \; > temp/1_human_remove/1_list_forward_sg.txt
#fi


#sleep 30

#if [ ! -e "temp/1_human_remove/1_list_reverse_sg.txt" ]; then
#  find "$raw" -type f -name "*_2.*" -exec realpath {} \; > temp/1_human_remove/1_list_reverse_sg.txt
#fi



#sleep 30


## 1.2_unio_list_fw_rv.txt. 
#################################################################################
## Crear un txt amb la info de list_forward_sf + list_reverse. Dins aquesta mateixa carpeta:



#paste -d ' ' temp/1_human_remove/1_list_forward_sg.txt temp/1_human_remove/1_list_reverse_sg.txt > temp/1_human_remove/1_filelist.txt

#sleep 30


## 1.3_sub_remove_human.txt
#################################################################################


#filelist_1=temp/1_human_remove/1_filelist.txt
filelist_1=/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/1_filelist.txt


m1=$(sed "${SLURM_ARRAY_TASK_ID}q;d" $filelist_1 | cut -d ' ' -f1)
m2=$(sed "${SLURM_ARRAY_TASK_ID}q;d" $filelist_1 | cut -d ' ' -f2)
id=$(echo $m1 | awk -F "/" '{print $NF}' | cut -f1 -d "." | sed 's/_R1//')




bowtie2 \
    -x /mnt/typhon/references/human/hg38/ncbi/indexes/bowtie2/genome \
    -p 8 \
    -1 ${m1} \
    -2 ${m2} \
    -S ${temp1}/${id}_human.sam \
    --very-sensitive-local \
    -k 1




samtools fastq -@ 8 \
    -1 ${out1}/${id}_nohuman.m1.fq \
    -2 ${out1}/${id}_nohuman.m2.fq \
    -f 12 ${temp1}/${id}_human.sam


rm ${temp1}/${id}_human.sam
