# Parse the IDESCAT EMEX responses fetched by 23a_fetch_municipalities.sh into one table (code, name, comarca, population, year).
import json, csv, sys, os
T = sys.argv[1]
w = csv.writer(open("reanalysis/out/23_municipalities_catalonia.csv", "w", newline="")); w.writerow(["code", "name", "comarca", "population", "year"])
for i in open(os.path.join(T, "ids.txt")).read().split():
    d = json.load(open(os.path.join(T, i + ".json")))["fitxes"]
    c = d["cols"]["col"]; ind = d["indicadors"]["i"]; ind = ind[0] if isinstance(ind, list) else ind
    w.writerow([i, c[0]["content"], c[1]["content"], ind["v"].split(",")[0], ind["r"]])
