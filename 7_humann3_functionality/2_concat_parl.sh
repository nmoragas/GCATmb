#!/bin/bash

#SBATCH --job-name=2con_par
#SBATCH --mem=40G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=2con2.txt
#SBATCH --error=2con2.txt
#SBATCH --chdir=.
#SBATCH --array=1-1220%25


#srun --pty bash
## cd /mnt/scratch/47813243S




############################
## 2_fusió parells
###########################

indir="./temp/3_dedup_trim/seq_output"

for r1 in "${indir}"/*m1.fq; do
    sample_id=$(basename "$r1" m1.fq)
    echo "${indir}/${sample_id}m1.fq ${indir}/${sample_id}m2.fq"
done > filelist.txt





filelist="./filelist_net.txt"
out2="./temp/concat_fq"
mkdir -p "$out2"

# Obtenir r1 i r2 des del filelist.txt
r1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$filelist" | cut -d ' ' -f1)
r2=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$filelist" | cut -d ' ' -f2)

sample_id=$(basename "$r1" m1.fq)

# Comprovació i concatenació
if [[ -f "$r1" && -f "$r2" ]]; then
    echo "Concatenant $sample_id"
    cat "$r1" "$r2" > "${out2}/${sample_id}_combined.fq"
else
    echo "ERROR: Fitxers no trobats: $r1 o $r2" >&2
    exit 1
fi