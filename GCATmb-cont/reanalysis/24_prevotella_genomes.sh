#!/bin/bash
# UHGG v2.0.2 inputs for 24a_prevotella_genomes.py / 24_prevotella_genomes.R (public EBI FTP; ~420 MB into .tmp/uhgg). Run from the project root.
set -e
B=http://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2; T=.tmp/uhgg; mkdir -p $T/fna
curl -s -m 900 -o $T/genomes-all_metadata.tsv $B/genomes-all_metadata.tsv
curl -s -m 300 -o $T/bac120_iqtree.nwk $B/phylogenies/bac120_iqtree.nwk
# species representatives of g__Prevotella (column 1 = genome, 14 = species rep, 15 = GTDB lineage)
awk -F'\t' '$15 ~ /g__Prevotella;/ && $1==$14 {print $1}' $T/genomes-all_metadata.tsv > $T/prev_reps.txt
xargs -P 6 -I{} sh -c "id={}; curl -s -m 300 --retry 3 -o $T/fna/\$id.fna $B/species_catalogue/\${id%??}/\$id/genome/\$id.fna" < $T/prev_reps.txt
uv run python reanalysis/24a_prevotella_genomes.py
