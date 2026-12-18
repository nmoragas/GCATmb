# Prevotella species of UHGG v2.0.2: pairwise ANI between species representative genomes (skani via pyskani) and, per species,
# where its genomes come from (country/continent of the source sample). Question: are the G2 species one clade (P. copri complex)
# and is P. rara outside it; are the G2 species typical of non-Westernised populations?
# Inputs (fetched by 24_prevotella_genomes.sh): .tmp/uhgg/genomes-all_metadata.tsv, .tmp/uhgg/fna/<rep>.fna
# Outputs: reanalysis/out/24_prevotella_ani.csv (long), reanalysis/out/24_prevotella_species.csv
import csv, os, collections, pyskani

T = ".tmp/uhgg"
meta = list(csv.DictReader(open(os.path.join(T, "genomes-all_metadata.tsv")), delimiter="\t"))
prev = [r for r in meta if "g__Prevotella;" in r["Lineage"]]
name = {r["Genome"]: r["Lineage"].split("s__")[1] for r in prev if r["Genome"] == r["Species_rep"]}

# per species: number of genomes, isolates, continents of the source samples
WEST = {"Europe", "North America", "Oceania"}   # mostly Westernised populations in UHGG
sp = collections.defaultdict(lambda: {"n": 0, "isolates": 0, "cont": collections.Counter(), "countries": collections.Counter()})
for r in prev:
    s = sp[r["Species_rep"]]; s["n"] += 1; s["isolates"] += r["Genome_type"] == "Isolate"
    s["cont"][r["Continent"]] += 1; s["countries"][r["Country"]] += 1
with open("reanalysis/out/24_prevotella_species.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["rep", "species", "n_genomes", "isolates", "pct_west", "pct_europe", "pct_asia", "pct_africa", "pct_south_america", "n_countries", "top_countries"])
    for rep, s in sp.items():
        known = sum(v for k, v in s["cont"].items() if k not in ("", "NA", "not provided"))
        pc = lambda k: round(100 * s["cont"][k] / known, 1) if known else ""
        w.writerow([rep, name[rep], s["n"], s["isolates"], round(100 * sum(s["cont"][k] for k in WEST) / known, 1) if known else "",
                    pc("Europe"), pc("Asia"), pc("Africa"), pc("South America"), len(s["countries"]), "; ".join("%s %d" % kv for kv in s["countries"].most_common(4))])

# ANI between representatives: sketch all, query each against the database (skani reports ANI only above ~80%)
db = pyskani.Database()
seqs = {}
for rep in name:
    seqs[rep] = [l.strip() for l in open(os.path.join(T, "fna", rep + ".fna")) if not l.startswith(">")]
    seqs[rep] = "".join(seqs[rep]).encode()
    db.sketch(rep, seqs[rep])
with open("reanalysis/out/24_prevotella_ani.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["query", "reference", "ani", "af_query", "af_reference"])
    for rep in name:
        for h in db.query(rep, seqs[rep]):
            if h.reference_name != rep:
                w.writerow([rep, h.reference_name, round(100 * h.identity, 2), round(100 * h.query_fraction, 1), round(100 * h.reference_fraction, 1)])
print("species", len(name), "genomes", len(prev))
