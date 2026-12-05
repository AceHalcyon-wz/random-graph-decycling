# -*- coding: utf-8 -*-
# r1625b_gbias.py : finite-G bias diagnostic for the excess estimator (subsample-size scaling).
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        runs.append(r)
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

rng = np.random.default_rng(777)
def exc_of(N):
    return float((N ** 2).mean() / N.mean() ** 2 - 1.0)

print("%3s %6s %10s %10s %10s %10s %10s %10s" % ("n", "Gall", "exc_all", "G=40", "G=80", "G=160", "G=320", "G=640"))
out = {}
for n in sorted(by):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in by[n]])
    Gall = len(N); ea = exc_of(N)
    row = {"Gall": Gall, "exc_all": ea}
    cells = []
    for G0 in (40, 80, 160, 320, 640):
        if Gall < 2 * G0:
            cells.append(None); continue
        vals = [exc_of(N[rng.choice(Gall, G0, replace=False)]) for _ in range(120)]
        row[G0] = (float(np.mean(vals)), float(np.std(vals, ddof=1)))
        cells.append("%+.5f" % np.mean(vals))
    out[n] = row
    print("%3d %6d %+10.5f %10s %10s %10s %10s %10s" % (n, Gall, ea, *[c if c else "-" for c in cells]))
json.dump(out, open("logs/r1625b_gbias.json", "w"), indent=1)

print()
print("=== bias vs G0 (delta = mean(G0) - exc_all), and 1/G scaling check ===")
for n in sorted(out):
    row = out[n]
    for G0 in (40, 80, 160, 320, 640):
        if G0 in row:
            m, s = row[G0]
            print("n=%2d G0=%3d  mean=%+.5f (sd %.5f)  delta=%+.5f  delta*G0=%+.2f" % (n, G0, m, s, m - row["exc_all"], (m - row["exc_all"]) * G0))
