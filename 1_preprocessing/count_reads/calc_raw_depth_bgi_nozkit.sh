#!/bin/bash
#SBATCH --job-name=raw_depth_bgi
#SBATCH --output=raw_depth_bgi_%j.out
#SBATCH --error=raw_depth_bgi_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G

set -euo pipefail

# =====================================================================
# CONFIG — edita aquests paths abans de llançar el script
# =====================================================================
DIR1="/mnt/nas-0/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/1r_enviament_2024-02-19"      # carpeta del 1r enviament de BGI
DIR2="/mnt/nas-0/typhon/data/metagenomics/GCATmb/BGI-Proquinorte/2n_enviament_2024-04-15/"      # carpeta del 2n enviament de BGI
OUTDIR="./raw_depth_results"    # on es guardaran els resultats
THREADS=8                       # nombre de fitxers processats en paral·lel
# =====================================================================

mkdir -p "$OUTDIR"

RAW_STATS="$OUTDIR/raw_counts.tsv"
PER_SAMPLE="$OUTDIR/per_sample_depth.tsv"
SUMMARY="$OUTDIR/summary_depth.txt"
FILELIST="$OUTDIR/fastq_filelist.txt"

echo "[INFO] Buscant fitxers FASTQ a: $DIR1 i $DIR2"

find "$DIR1" "$DIR2" -type f \( -name "*.fastq.gz" -o -name "*.fq.gz" -o -name "*.fastq" -o -name "*.fq" \) \
    > "$FILELIST"

N_FILES=$(wc -l < "$FILELIST")
echo "[INFO] Trobats $N_FILES fitxers FASTQ"

if [ "$N_FILES" -eq 0 ]; then
    echo "[ERROR] No s'ha trobat cap fitxer FASTQ. Revisa els paths DIR1/DIR2."
    exit 1
fi

# =====================================================================
# Compta reads per fitxer (num_lines / 4), paral·lelitzat amb xargs.
# Fa servir 'zcat' per als .gz i 'cat' per als no comprimits.
# =====================================================================
count_reads() {
    f="$1"
    if [[ "$f" == *.gz ]]; then
        n=$(zcat "$f" | wc -l)
    else
        n=$(wc -l < "$f")
    fi
    echo -e "${f}\t$((n / 4))"
}
export -f count_reads

echo "[INFO] Comptant reads (això pot trigar segons mida i nombre de fitxers)..."
echo -e "file\tnum_seqs" > "$RAW_STATS"
cat "$FILELIST" | xargs -P "$THREADS" -I{} bash -c 'count_reads "$@"' _ {} >> "$RAW_STATS"

echo "[INFO] Recompte cru escrit a $RAW_STATS"

# =====================================================================
# Parseig del nom de mostra + mate (R1/R2) a partir del nom de fitxer.
# Suporta les convencions habituals de BGI/nomenclatura del pipeline:
#   SAMPLE_R1 / SAMPLE_R2   SAMPLE.R1 / SAMPLE.R2   SAMPLE-R1 / SAMPLE-R2
#   SAMPLE_1  / SAMPLE_2    SAMPLE.1  / SAMPLE.2    SAMPLE-1  / SAMPLE-2
# =====================================================================
python3 - "$RAW_STATS" "$PER_SAMPLE" <<'PYEOF'
import sys, re, csv
from collections import defaultdict

raw_stats_file, out_file = sys.argv[1], sys.argv[2]

pattern = re.compile(r'^(.*?)[._-][Rr]?([12])\.(fastq|fq)(\.gz)?$')

sample_reads = defaultdict(dict)  # sample -> {'1': n_reads, '2': n_reads}

with open(raw_stats_file) as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        path = row['file']
        fname = path.rstrip('/').split('/')[-1]
        n_seqs = int(row['num_seqs'])
        m = pattern.match(fname)
        if not m:
            print(f"[WARN] No s'ha pogut parsejar el nom de mostra: {fname}", file=sys.stderr)
            continue
        sample, mate = m.group(1), m.group(2)
        sample_reads[sample][mate] = n_seqs

with open(out_file, 'w', newline='') as out:
    writer = csv.writer(out, delimiter='\t')
    writer.writerow(['sample', 'R1_reads', 'R2_reads', 'total_reads_R1_plus_R2', 'read_pairs'])
    for sample, mates in sorted(sample_reads.items()):
        r1 = mates.get('1', 0)
        r2 = mates.get('2', 0)
        total = r1 + r2
        pairs = min(r1, r2) if (r1 and r2) else max(r1, r2)
        if r1 and r2 and r1 != r2:
            print(f"[WARN] {sample}: R1 ({r1}) != R2 ({r2}) — revisa aquesta mostra", file=sys.stderr)
        writer.writerow([sample, r1, r2, total, pairs])
PYEOF

echo "[INFO] Taula per mostra escrita a $PER_SAMPLE"

# =====================================================================
# Càlcul de mínim / mediana / màxim, combinant els dos enviaments
# =====================================================================
python3 - "$PER_SAMPLE" "$SUMMARY" <<'PYEOF'
import sys, csv, statistics

per_sample_file, summary_file = sys.argv[1], sys.argv[2]

totals, pairs, samples = [], [], []
with open(per_sample_file) as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        samples.append(row['sample'])
        totals.append(int(row['total_reads_R1_plus_R2']))
        pairs.append(int(row['read_pairs']))

with open(summary_file, 'w') as out:
    out.write(f"N mostres (2 enviaments combinats): {len(totals)}\n\n")

    out.write("=== Reads totals (R1 + R2) ===\n")
    out.write(f"Min:    {min(totals)}  (mostra: {samples[totals.index(min(totals))]})\n")
    out.write(f"Median: {statistics.median(totals)}\n")
    out.write(f"Max:    {max(totals)}  (mostra: {samples[totals.index(max(totals))]})\n\n")

    out.write("=== Parelles de lectures (read pairs / fragments) ===\n")
    out.write(f"Min:    {min(pairs)}  (mostra: {samples[pairs.index(min(pairs))]})\n")
    out.write(f"Median: {statistics.median(pairs)}\n")
    out.write(f"Max:    {max(pairs)}  (mostra: {samples[pairs.index(max(pairs))]})\n")

print(open(summary_file).read())
PYEOF

echo "[INFO] Resum final escrit a $SUMMARY"
echo "[DONE] Revisa $OUTDIR per tots els fitxers generats."
