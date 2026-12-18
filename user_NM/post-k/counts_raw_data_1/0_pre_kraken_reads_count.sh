#/bin/bash

#$ -cwd
#$ -S /bin/bash
#$ -pe smp 8
#$ -l mf=28G
#$ -N k_reads
#$ -e logs_reads
#$ -o logs_reads


#!/bin/bash


## Repetit per:

#  1 - /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/F23A430002303_HOMevhiM_20240402101756/soapnuke/clean
#  2 - /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/F23A430002303_HUMidtnM_20240326175617/soapnuke/clean
#  3 - /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/F23A430002303_HUMraxeM_20240329141834/soapnuke/clean
#  4 - /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/F23A430002303_HUMrtsbM_20240326135744/soapnuke/clean
#  5 - /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/F23A430002303_HUMsultM_20240329141146/soapnuke/clean





################################################################## 1 
# Arxiu de sortida per emmagatzemar la llista de lectures
resultats_1="llista_raw_read_count_1.txt"
touch "$resultats_1"



# Itera sobre cada arxiu .fq a la carpeta especificada
for fq_file1 in /mnt/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19/*/soapnuke/clean/*/*.fq.gz; do
    # Compte el nombre de lectures de l'arxiu .fq
    num_reads1=$(wc -l < "$fq_file1")
    num_reads1=$((num_reads1 / 4))
    
    # Imprimeix el nom de l'arxiu i el nombre de lectures, i guarda-ho a l'arxiu de sortida
    echo "Arxiu: $fq_file1, Lectures: $num_reads1" >> "$resultats_1"
done

echo "Llistat de lectures guardat a $resultats_1"






