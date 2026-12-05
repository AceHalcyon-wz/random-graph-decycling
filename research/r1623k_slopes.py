# -*- coding: utf-8 -*-
import json, math, statistics, sys
sys.stdout.reconfigure(encoding='utf-8')
d4 = json.load(open("logs/r1623a_beta_d4.json", encoding="utf-8"))
d3 = json.load(open("logs/r1623a_beta_d3.json", encoding="utf-8"))
sec = json.load(open("logs/r1623b_sectors_d4.json", encoding="utf-8"))
def loglog(pts):
    ns=[math.log(p[0]) for p in pts]; ys=[math.log(p[1]) for p in pts]
    mn=statistics.mean(ns); my=statistics.mean(ys)
    s=sum((a-mn)*(b-my) for a,b in zip(ns,ys))/sum((a-mn)**2 for a in ns)
    res=[b-my-s*(a-mn) for a,b in zip(ns,ys)]
    se=math.sqrt(sum(r*r for r in res)/(len(ns)-2)/sum((a-mn)**2 for a in ns))
    return s,se
scan=[(r["n"],r["excess"]) for r in d4 if abs(r["k"]/r["n"]-1/3)<1e-9]
print("scan series at beta=1/3:", ["%d:%.5f"%p for p in scan], " slope=%.3f+-%.3f" % loglog(scan))
sect=[(r["n"],r["excess"]) for r in sec if abs(r["beta"]-1/3)<1e-9]
print("sector series:", ["%d:%.5f"%p for p in sect[:5]], " slope=%.3f+-%.3f" % loglog(sect[:5]), "; with 27,30: %.3f+-%.3f" % loglog(sect))
# interior local slopes (d=4): exclude windows touching the extreme ends (first and last of each n)
sl=[]
for n in sorted({r["n"] for r in d4}):
    pts=sorted([r for r in d4 if r["n"]==n], key=lambda r:r["k"])
    vals=[]
    for a,b in zip(pts,pts[1:]):
        if a["excess"]>0 and b["excess"]>0:
            vals.append((math.log(b["excess"])-math.log(a["excess"]))/((b["k"]-a["k"])/n))
    sl += vals[1:-1] if len(vals)>2 else vals
sl3=[]
for n in sorted({r["n"] for r in d3}):
    pts=sorted([r for r in d3 if r["n"]==n], key=lambda r:r["k"])
    vals=[]
    for a,b in zip(pts,pts[1:]):
        if a["excess"]>0 and b["excess"]>0:
            vals.append((math.log(b["excess"])-math.log(a["excess"]))/((b["k"]-a["k"])/n))
    sl3 += vals[1:-1] if len(vals)>2 else vals
print("\nd=4 interior slopes (n=%d): mean=%.1f median=%.1f sd=%.1f min=%.1f max=%.1f, n_win=%d"
      % (len(sl), statistics.mean(sl), statistics.median(sl), statistics.stdev(sl), min(sl), max(sl), len(sl)))
print("d=3 interior slopes: mean=%.1f median=%.1f sd=%.1f min=%.1f max=%.1f, n_win=%d"
      % (statistics.mean(sl3), statistics.median(sl3), statistics.stdev(sl3), min(sl3), max(sl3), len(sl3)))
print("all interior: median=%.1f" % statistics.median(sl+sl3))
print("\ncrossover: excess_ambient=0.092 (median), c1 C_1/sqrt(n) => n = (0.3140/0.092)^2 = %.1f" % ((0.3140/0.092)**2))
print("excess at n=12: c1=%.4f ambient=%.4f ; n=24: c1=%.4f ambient=%.4f ; n=30: c1=%.4f ambient=%.4f"
      % (0.3140/math.sqrt(12),0.0773, 0.3140/math.sqrt(24),0.1012, 0.3140/math.sqrt(30),0.1467))
