# -*- coding: utf-8 -*-
# r1623f_fits.py : quantitative fits for R1623 (beta-scan law + saturation-point constant + log-slopes)
import json, math, sys
sys.stdout.reconfigure(encoding='utf-8')

def wmean(pts):  # pts = [(x, se)]
    w = [1.0/(s*s) for _, s in pts]
    sw = sum(w); m = sum(wi*x for wi, (x, _) in zip(w, pts))/sw
    chi2 = sum(wi*(x-m)**2 for wi, (x, _) in zip(w, pts))
    return m, 1.0/math.sqrt(sw), chi2, len(pts)-1

d4 = json.load(open("logs/r1623a_beta_d4.json", encoding="utf-8"))
d3 = json.load(open("logs/r1623a_beta_d3.json", encoding="utf-8"))
def tab(rows, tag):
    print("=== %s" % tag)
    for r in rows:
        print("  n=%2d k=%2d beta=%.4f EN=%10.3f excess=%+.6f se=%.6f" % (r["n"], r["k"], r["k"]/r["n"], r["EN"], r["excess"], r["se"]))
tab(d4, "beta-scan d=4"); tab(d3, "beta-scan d=3")

# local log-slopes per n (d=4)
print("\n-- local slopes s = d ln(excess)/d beta  (d=4)")
for n in sorted({r["n"] for r in d4}):
    pts = sorted([r for r in d4 if r["n"] == n], key=lambda r: r["k"])
    ss = []
    for a, b in zip(pts, pts[1:]):
        if a["excess"] > 0 and b["excess"] > 0:
            s = (math.log(b["excess"])-math.log(a["excess"]))/((b["k"]-a["k"])/n)
            ss.append(s)
    print("  n=%2d slopes=%s" % (n, " ".join("%.1f" % x for x in ss)))

# saturation point constant from the sector runs (d=4, beta = 1/3)
sec = json.load(open("logs/r1623b_sectors_d4.json", encoding="utf-8"))
sat = [(r["excess"], r["se"]) for r in sec if abs(r["beta"]-1/3) < 1e-9]
print("\n-- raw excess at beta=b(4)=1/3 (sector run):", " ".join("%.4f+-%.4f" % p for p in sat))
m, se, chi2, dof = wmean(sat); print("   weighted mean = %.5f +- %.5f, chi2=%.2f/%d" % (m, se, chi2, dof))
m6, se6, chi26, dof6 = wmean(sat[:6]); print("   excluding n=30: %.5f +- %.5f, chi2=%.2f/%d" % (m6, se6, chi26, dof6))

# independent second series at beta=1/3 from r1619f (edge channel counts, same quantity)
f = [(0.07224,0.00671),(0.09333,0.00753),(0.08862,0.00772),(0.09151,0.00683),(0.09573,0.01049),(0.13097,0.02178)]
mb, seb, chi2b, dofb = wmean(f + sat)
print("   combined with r1619f series (13 points): %.5f +- %.5f, chi2=%.2f/%d" % (mb, seb, chi2b, dofb))
m9, se9, chi29, dof9 = wmean(f[:5] + sat[:6]); print("   combined, dropping n=27/30 outliers: %.5f +- %.5f, chi2=%.2f/%d" % (m9, se9, chi29, dof9))

# d=4 off-saturation beta=1/4 series
print("\n-- d=4 beta=1/4 excess vs n (drift check)")
q = [(r["n"], r["excess"], r["se"]) for r in sec if abs(r["beta"]-0.25) < 1e-9]
for n, x, s in q: print("   n=%2d %.6f +- %.6f" % (n, x, s))
import statistics
xs = [math.log(x) for _, x, _ in q]; ns = [math.log(n) for n, _, _ in q]
sl = sum((a-statistics.mean(ns))*(b-statistics.mean(xs)) for a, b in zip(ns, xs))/sum((a-statistics.mean(ns))**2 for a in ns)
print("   log-log slope = %.3f" % sl)

# d=3 saturation point
sec3 = json.load(open("logs/r1623b_sectors_d3.json", encoding="utf-8"))
print("\n-- d=3 beta=1/4 (=b(3)) excess vs n")
q3 = [(r["n"], r["excess"], r["se"]) for r in sec3 if abs(r["beta"]-0.25) < 1e-9]
for n, x, s in q3: print("   n=%2d %.6f +- %.6f  EX=%.1f" % (n, x, s, [r["EX"] for r in sec3 if r["n"]==n and abs(r["beta"]-0.25)<1e-9][0]))
