import json, glob, sys
sys.stdout.reconfigure(encoding="utf-8")
for p in sorted(glob.glob("logs/r1624a_far*.json")):
    try: d = json.load(open(p, encoding="utf-8"))
    except Exception as e: print(p, "ERR", e); continue
    for r in d:
        if r["d"] != 4: continue
        print("%-28s n=%2d G=%4d seed=%s EX=%9.2f exc=%s" % (p, r["n"], r["G"], r.get("seed"), r["EX"], ("%.5f" % (r["ratio"] - 1)) if "ratio" in r else "-"))
