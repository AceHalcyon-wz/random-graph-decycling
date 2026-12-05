# -*- coding: utf-8 -*-
# r1623i_stats.py : statistics for R1623: saturation-point constant, n-slopes, cross-run prediction test
import json, math, statistics, sys
sys.stdout.reconfigure(encoding='utf-8')
sec = json.load(open("logs/r1623b_sectors_d4.json", encoding="utf-8"))
sat = [(r["n"], r["excess"], r["se"], r["G"]) for r in sec if abs(r["beta"]-1/3) < 1e-9]
r1619f = [(12,0.07224,0.00671,300),(15,0.09333,0.00753,300),(18,0.08862,0.00772,300),
          (21,0.09151,0.00683,300),(24,0.09573,0.01049,200),(27,0.13097,0.02178,60)]
allp = sat + r1619f
xs = [p[1] for p in allp]
print("beta=1/3 (d=4): %d runs" % len(xs))
print("  values:", " ".join("%.4f" % x for x in xs))
print("  mean=%.4f  median=%.4f  sd=%.4f  se(mean)=%.4f" % (statistics.mean(xs), statistics.median(xs), statistics.stdev(xs), statistics.stdev(xs)/math.sqrt(len(xs))))
print("  median |x-med| (robust sd) = %.4f" % statistics.median([abs(x-statistics.median(xs)) for x in xs]))
def loglog(pts):
    ns=[math.log(p[0]) for p in pts]; ys=[math.log(p[1]) for p in pts]
    mn=statistics.mean(ns); my=statistics.mean(ys)
    s=sum((a-mn)*(b-my) for a,b in zip(ns,ys))/sum((a-mn)**2 for a in ns)
    res=[b-my-s*(a-mn) for a,b in zip(ns,ys)]
    se=math.sqrt(sum(r*r for r in res)/(len(ns)-2)/sum((a-mn)**2 for a in ns))
    return s, se
print("  log-log n-exponent (7 sector points): %.3f +- %.3f" % loglog(sat))
print("  log-log n-exponent (6, drop n=30):    %.3f +- %.3f" % loglog(sat[:6]))
print("  log-log n-exponent (13 runs):         %.3f +- %.3f" % loglog(allp))
print("  log-log n-exponent (high-G 5 pts, n=12..24): %.3f +- %.3f" % loglog(sat[:5]))
print("\nprediction test: ratio_c1 = 1 + C_1/sqrt(n), C_1 = 0.3140 (R1621)")
for x in sec:
    if abs(x["beta"]-1/3) > 1e-9: continue
    EX = x["EX"]; EXs = x["EX_s"]; M = x["M"]
    f1 = EXs[0]/EX
    rc1 = M[0][0]/f1**2 if f1 > 0 else float('nan')
    pred = 1.0 + 0.3140/math.sqrt(x["n"])
    print("  n=%2d  ratio_c1 measured=%.4f  predicted=%.4f  ratio=%.4f   f1=%.4f  own=f1^2*(r-1)=%+.5f"
          % (x["n"], rc1, pred, rc1/pred, f1, f1**2*(rc1-1.0)))
print("\nd=4 beta=1/4 series (off-saturation): log-log slope")
q=[(r["n"],r["excess"]) for r in sec if abs(r["beta"]-0.25)<1e-9]
print("  %.3f +- %.3f  points %s" % (loglog(q)[0], loglog(q)[1], ["%d:%.6f"%p for p in q]))
