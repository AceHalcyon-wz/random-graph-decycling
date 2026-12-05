# -*- coding: utf-8 -*-
# r1623j_d3sectors.py : sector table for d=3 at beta = b(3) = 1/4, plus combined n-exponent for d=4 beta=1/3
import json, math, statistics, sys
sys.stdout.reconfigure(encoding='utf-8')
names = ["c1","pfm","anom"]
rows = [r for r in json.load(open("logs/r1623b_sectors_d3.json", encoding="utf-8")) if abs(r["beta"]-0.25) < 1e-9]
print("=== d=3, beta = b(3) = 1/4  (G=%s)" % [r["G"] for r in rows])
print("  n   EX      excess      f_c1   f_pfm  f_anom  r_c1   r_pfm  r_anom   R12   R13   R23   own(c1/pfm/anom)   cross(12/13/23)")
for r in rows:
    EX=r["EX"]; M=r["M"]; EXs=r["EX_s"]
    f=[EXs[i]/EX for i in range(3)]
    ratio=[M[i][i]/f[i]**2 if f[i]>1e-12 else float('nan') for i in range(3)]
    R={}
    for i in range(3):
        for j in range(i+1,3):
            R[(i,j)] = M[i][j]/(f[i]*f[j]) if f[i]*f[j]>1e-12 else float('nan')
    own=[f[i]**2*(ratio[i]-1.0) if f[i]>1e-12 else 0.0 for i in range(3)]
    cross=[2*f[i]*f[j]*(R[(i,j)]-1.0) if f[i]*f[j]>1e-12 else 0.0 for (i,j) in [(0,1),(0,2),(1,2)]]
    tot=sum(M[i][j] for i in range(3) for j in range(3))
    print("%3d %9.1f %+.6f  %.4f %.4f %.4f  %.4f %.4f %.4f  %.3f %.3f %.3f  %+.5f %+.5f %+.5f  %+.5f %+.5f %+.5f (cl %+.1e)"
          % (r["n"],EX,r["excess"],f[0],f[1],f[2],ratio[0],ratio[1],ratio[2],R[(0,1)],R[(0,2)],R[(1,2)],
             own[0],own[1],own[2],cross[0],cross[1],cross[2], tot-r["ratio"]))
print("  anom structure: ncomp_anom/pos_anom:", " ".join("%d:%.2f/%.2f"%(r["n"],r["ncomp_anom_mean"],r["pos_anom_mean"]) for r in rows))

def loglog(pts):
    ns=[math.log(p[0]) for p in pts]; ys=[math.log(p[1]) for p in pts]
    mn=statistics.mean(ns); my=statistics.mean(ys)
    s=sum((a-mn)*(b-my) for a,b in zip(ns,ys))/sum((a-mn)**2 for a in ns)
    res=[b-my-s*(a-mn) for a,b in zip(ns,ys)]
    se=math.sqrt(sum(r*r for r in res)/(len(ns)-2)/sum((a-mn)**2 for a in ns))
    return s,se
print("\n-- d=3 sat excess log-log slope: %.3f +- %.3f" % loglog([(r["n"],r["excess"]) for r in rows]))
print("-- d=3 sat excess*sqrt(n):", " ".join("%d:%.4f"%(r["n"],r["excess"]*math.sqrt(r["n"])) for r in rows))

# d=4: combine both independent series at beta=1/3 (scan + sector runs)
pair = {12:[0.0742,0.0804],15:[0.0869,0.0831],18:[0.0918,0.0972],21:[0.0922,0.0939],24:[0.1110,0.0914]}
pts=[(n,sum(v)/len(v)) for n,v in sorted(pair.items())]
print("\n-- d=4 beta=1/3: per-n average of two independent series:", ["%d:%.4f"%p for p in pts])
print("   log-log slope over n=12..24 (10 runs): %.3f +- %.3f" % loglog(pts))
# and with n=27,30 sector points appended
pts2 = pts + [(27,0.0848),(30,0.1467)]
print("   with n=27,30: %.3f +- %.3f" % loglog(pts2))
