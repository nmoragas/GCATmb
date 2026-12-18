#!/bin/bash
# Population of every Catalan municipality (IDESCAT EMEX API, public). All 947 municipalities are fetched, so no cohort data is sent.
# curl, not python urllib: urllib stalls behind the sandbox proxy. Output: reanalysis/out/23_municipalities_catalonia.csv. Run from the project root.
set -e
T=.tmp/mun; mkdir -p "$T"
curl -s -m 30 "https://api.idescat.cat/emex/v1/nodes.json?tipus=mun&lang=en" -o "$T/nodes.json"
python3 -c 'import json,sys; print("\n".join(n["id"] for n in json.load(open(sys.argv[1]))["fitxes"]["v"]))' "$T/nodes.json" > "$T/ids.txt"
xargs -P 4 -I{} curl -s -m 20 --retry 3 -o "$T/{}.json" "https://api.idescat.cat/emex/v1/dades.json?id={}&i=f171&lang=en" < "$T/ids.txt"
python3 reanalysis/23a_parse_municipalities.py "$T"
