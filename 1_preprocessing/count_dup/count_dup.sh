#!/bin/bash
#SBATCH --job-name=fastqc_metagenomics
#SBATCH --output=fastqc_%j.out
#SBATCH --error=fastqc_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G


# Carregar mòduls si és necessari (descomenta i adapta al teu clúster)
module load apps/fastqc
module load apps/multiqc/1.25.1

DIR1="/mnt/nas-0/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19"
DIR2="/mnt/nas-0/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/2n_enviament_2024-04-15"
OUT_DIR="./fastqc_results"
NCPUS=${SLURM_CPUS_PER_TASK:-8}

mkdir -p "${OUT_DIR}"

echo "Iniciant l'anàlisi de FastQC amb ${NCPUS} processos en paral·lel..."

# Clau de l'optimització: -P llança N processos FastQC EN PARAL·LEL,
# cadascun d'un sol fil (-t 1). Així s'ocupen realment els 8 cores.
# A més, saltem els fitxers que ja tinguin el .zip generat (resumible).
find "${DIR1}" "${DIR2}" -type f -name "*.fq.gz" -print0 | \
  xargs -0 -P "${NCPUS}" -I {} bash -c '
    f="{}"
    base=$(basename "$f" .fq.gz)
    if [[ -f "'"${OUT_DIR}"'/${base}_fastqc.zip" ]]; then
      echo "Ja fet, saltant: $base"
    else
      fastqc -t 1 -o "'"${OUT_DIR}"'" "$f"
    fi
  '

echo "FastQC finalitzat. Iniciant MultiQC..."

multiqc "${OUT_DIR}" -o "${OUT_DIR}" --title "Informe de Duplicats - Dades Crues" --force

# Calcular la mitjana de % de duplicats de totes les mostres
STATS_FILE="${OUT_DIR}/Informe-de-Duplicats-Dades-Crues_multiqc_report_data/multiqc_fastqc.txt"
if [[ -f "${STATS_FILE}" ]]; then
  awk -F'\t' '
    NR==1 {
      for (i=1; i<=NF; i++) if ($i ~ /[Dd]uplicate/) col=i
      next
    }
    col>0 && $col != "" {
      sum += $col; n++
    }
    END {
      if (n>0) printf "Mitjana de %% duplicats (%d mostres): %.2f%%\n", n, sum/n
      else print "AVÍS: no s'ha trobat cap columna de duplicats a l'informe."
    }
  ' "${STATS_FILE}" | tee "${OUT_DIR}/mitjana_duplicats.txt"
else
  echo "AVÍS: no s'ha trobat ${STATS_FILE}"
fi

echo "Procés completat correctament!"
