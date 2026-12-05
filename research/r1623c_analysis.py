# -*- coding: utf-8 -*-
# r1623c_analysis.py : sector-resolved anatomy of the raw second-moment excess at the saturation point.
import json, sys
sys.stdout.reconfigure(encoding='utf-8')
names = ["c1", "pfm", "anom"]
def analyze(path, tag):
    rows = json.load(open(path, encoding='utf-8'))
    print("=== %s   excess decomposition: ratio-1 = sum_s f_s^2(ratio_s-1) + 2 sum_{s<t} f_s f_t (R_st-1)" % tag)
    print("  n   EX       exc_raw     " + " ".join("f_%-5s  r_%-6s" % (nm, nm) for nm in names) + "  R12    R13    R23   contributions diag/off/raw")
    for r in rows:
        EX = r["EX"]; M = r["M"]; EXs = r["EX_s"]
        f = [EXs[i] / EX for i in range(3)]
        ratio = [M[i][i] / f[i] ** 2 if f[i] > 1e-12 else float('nan') for i in range(3)]
        R = {}
        for i in range(3):
            for j in range(i + 1, 3):
                R[(i, j)] = M[i][j] / (f[i] * f[j]) if f[i] * f[j] > 1e-12 else float('nan')
        diag = sum(f[i] ** 2 * (ratio[i] - 1.0) for i in range(3) if f[i] > 1e-12)
        off = sum(2 * f[i] * f[j] * (R[(i, j)] - 1.0) for (i, j) in R if f[i] * f[j] > 1e-12)
        tot = sum(M[i][j] for i in range(3) for j in range(3))
        print("%3d %8.2f %+0.6f  " % (r["n"], EX, r["excess"]) +
              " ".join("%7.4f %8.4f" % (f[i], ratio[i]) for i in range(3)) +
              "  %6.3f %6.3f %6.3f   %+0.5f %+0.5f %+0.5f (closed %+0.2e)"
              % (R[(0,1)], R[(0,2)], R[(1,2)], diag, off, tot - 1.0, tot - r["ratio"]))
        # per-sector own contribution
        print("        own: c1 %+0.5f  pfm %+0.5f  anom %+0.5f   cross: 1-2 %+0.5f  1-3 %+0.5f  2-3 %+0.5f"
              % (f[0]**2*(ratio[0]-1.0) if f[0]>0 else 0.0, f[1]**2*(ratio[1]-1.0) if f[1]>0 else 0.0,
                 f[2]**2*(ratio[2]-1.0) if f[2]>0 else 0.0,
                 2*f[0]*f[1]*(R[(0,1)]-1.0) if f[0]*f[1]>0 else 0.0,
                 2*f[0]*f[2]*(R[(0,2)]-1.0) if f[0]*f[2]>0 else 0.0,
                 2*f[1]*f[2]*(R[(1,2)]-1.0) if f[1]*f[2]>0 else 0.0))
for p, t in (("logs/r1623b_sectors_d4.json", "d=4, beta = 1/3 (= b(4))"), ("logs/r1623b_sectors_d3.json", "d=3")):
    try: analyze(p, t)
    except Exception as e: print("skip", p, e)
