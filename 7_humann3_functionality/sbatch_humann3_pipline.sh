#!/bin/bash
#SBATCH --job-name=humann3_pip          # Nom del treball
#SBATCH --mem=360G                 # Mem?ria sol?licitada (150 GB)
#SBATCH --output=humann3.txt         # Fitxer de sortida
#SBATCH --error=humann3.txt           # Redirigeix els errors al mateix fitxer que la sortida
#SBATCH --chdir=.                  # Executar el treball al directori actual


############ ON GOINGGGGG



# cridar moduls:
#----------------------------------
module load apps/java 
module load apps/bowtie2/2.5.4
module load apps/samtools/1.21
module load apps/bbmap/39.12

module load apps/humann3
conda install -c bioconda metaphlan


# Definició de rutes de les dades:
#------------------------------------
n=1300  #n mostres
raw="/mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/"
quality=20
set -e




# Definició rutes 
# No tocar:
#---------------------------------------------

mkdir -p temp/1_human_remove/human
mkdir -p temp/1_human_remove/nohuman
temp1=./temp/1_human_remove/human
out1=./temp/1_human_remove/nohuman


############################
## 1_human_remove
###########################


## 1.1_generacio_list_fw_rv.txt
#################################################################################



if [ ! -e "temp/1_human_remove/1_list_forward_sg.txt" ]; then
  find "$raw" -type f -name "*_1.*" -exec realpath {} \; > temp/1_human_remove/1_list_forward_sg.txt
fi


sleep 30

if [ ! -e "temp/1_human_remove/1_list_reverse_sg.txt" ]; then
  find "$raw" -type f -name "*_2.*" -exec realpath {} \; > temp/1_human_remove/1_list_reverse_sg.txt
fi



sleep 30


## 1.2_unio_list_fw_rv.txt. 
#################################################################################
## Crear un txt amb la info de list_forward_sf + list_reverse. Dins aquesta mateixa carpeta:



paste -d ' ' temp/1_human_remove/1_list_forward_sg.txt temp/1_human_remove/1_list_reverse_sg.txt > temp/1_human_remove/1_filelist.txt

sleep 30


## 1.3_sub_remove_human.txt
#################################################################################


filelist_1=temp/1_human_remove/1_filelist.txt



m1=$(sed "${SGE_TASK_ID}q;d" $filelist_1 | cut -d ' ' -f1)
m2=$(sed "${SGE_TASK_ID}q;d" $filelist_1 | cut -d ' ' -f2)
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



############################
## 2_fusió parells
###########################

mkdir -p temp/1_human_remove/nohuman/concat
out2=./temp/1_human_remove/nohuman/concat
out1=./temp/1_human_remove/nohuman

for r1 in "${out1}"/*m1.fq; do
    sample_id=$(basename "$r1" m1.fq)
    r2="${out1}/${sample_id}m2.fq"
    
    cat "${out1}/${sample_id}_nohuman.m1.fq" "${out1}/${sample_id}_nohuman.m2.fq" > "${out2}/${sample_id}_nohuman_combined.fq"

    
done

############################
## 3_humann3
###########################



# Definir directoris bd
#---------------------------------

nucleotide_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/chocophlan/"
protein_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/uniref90/"
metaphlan_db="/mnt/typhon/data/references/metagenomics_dynamic/HUMAnN3/metaphlan/"


# Fitxer d'entrada i carpeta de sortida
# ----------------------------------------
input_file="demo.fastq.gz"
output_dir="demo_fastq"





# Execució de HUMAnN amb les bases de dades definides
humann --input "$input_file" \
       --nucleotide-database "$nucleotide_db" \
       --protein-database "$protein_db" \
       --output "$output_dir" \
       --metaphlan-options "--bowtie2db $metaphlan_db"

##############  a modificar

# Llista de cromosomes (1-22 + X)
chroms=( {1..22} X )


# Processar cada cromosoma
for chrom in "${chroms[@]}"; do
    # Indexar els fitxers VCF d'ambdues carpetes
    bcftools index "${dataDirs1}chr${chrom}.vcf.gz"
    bcftools index "${dataDirs2}chr${chrom}.dose.vcf.gz"

    # Fusionar els fitxers VCF de les dues carpetes
    bcftools merge -m all "${dataDirs1}chr${chrom}.vcf.gz" "${dataDirs2}chr${chrom}.dose.vcf.gz" -Oz -o "${resDir}CNIO2024_chr${chrom}_all.dose.vcf.gz"

    # Indexar el fitxer resultant
    bcftools index "${resDir}CNIO2024_chr${chrom}_all.dose.vcf.gz"
done
