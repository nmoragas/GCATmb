#!/bin/bash

#SBATCH --job-name=2concat
#SBATCH --mem=40G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=2concat.txt
#SBATCH --error=2concat.txt
#SBATCH --chdir=.
##SBATCH --array=1-1300%25


#srun --pty bash
## cd /mnt/scratch/47813243S




############################
## 2_fusió parells
###########################

indir="./temp/3_dedup_trim/seq_output"
out2="./temp/concat_fq"

mkdir -p "$out2"

for r1 in "${indir}"/*m1.fq; do
    sample_id=$(basename "$r1" m1.fq)
    r2="${indir}/${sample_id}m2.fq"

    if [[ -f "$r1" && -f "$r2" ]]; then
        cat "$r1" "$r2" > "${out2}/${sample_id}_combined.fq"
    else
        echo "ERROR: No trobat $r1 o $r2" >&2
    fi
done




    # Eliminem els arxius originals després de la concatenació
#    rm "${indir}/${sample_id}m1.fq" "${indir}/${sample_id}m2.fq"
#done

############# PENDENT PARAL·LELITZACIO

#cat "${out1}/997884701C_1_nohuman.m1.fq" "${out1}/997884701C_1_nohuman.m2.fq" > "${out2}/997884701C_1_nohuman_combined.fq"


