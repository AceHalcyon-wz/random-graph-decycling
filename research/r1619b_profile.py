# -*- coding: utf-8 -*-
"""R1619 补充：剖面塌缩诊断（中心偏移 O(n^-1/2) vs 翼部非塌缩）。数据 = logs/r1618d_ratio.log / r1618b_*.log 的 rho 剖面。"""
import math, json
PROF = {
 12: (8,  {4:2.4889,5:0.5595,6:0.5914,7:2.3501,8:49.9832}),
 15: (10, {5:3.0701,6:0.7680,7:0.5495,8:1.0132,9:6.0995,10:180.0}),
 18: (12, {6:3.7971,7:0.9703,8:0.5720,9:0.7216,10:2.0731,11:17.3942,12:669.2141}),
 21: (14, {7:4.6878,8:1.2167,9:0.6355,10:0.6184,11:1.1691,12:4.7248,13:51.0680,14:2476.6770}),
 24: (16, {8:5.9460,9:1.5520,10:0.7170,11:0.5862,12:0.8433,13:2.2420,14:11.6480,15:158.5050,16:9493.6230}),
 27: (18, {9:7.1390,10:1.9190,11:0.8570,12:0.6062,13:0.6930,14:1.3280,15:4.4956,16:29.6370,17:501.5620,18:37434.7040}),
 30: (20, {10:9.0940,11:2.4280,12:0.9940,13:0.6397,14:0.6282,15:0.9612,16:2.3840,17:10.1700,18:83.5200,19:1627.9000,20:1.362e5}),
}
print("n   k   r*     sd     | centre points |t|<=0.7 :  r  t     rho    (rho-1)sqrt(n)")
cen = []
for n,(k,prof) in sorted(PROF.items()):
    rstar = k*k/n; sd = math.sqrt(k*k*(n-k)**2/(n*n*(n-1)))
    row=[]
    for r in sorted(prof):
        t=(r-rstar)/sd
        if abs(t)<=0.7:
            v=(prof[r]-1)*math.sqrt(n); cen.append((n,r,t,v)); row.append((r,t,prof[r],v))
    print(f"{n:3d} {k:3d} {rstar:6.3f} {sd:5.3f} | " + "  ".join(f"{r},{t:+.2f},{rho:.3f},{v:+.2f}" for r,t,rho,v in row))
vs=[v for _,_,_,v in cen]
print(f"\ncentre offset range: {min(vs):+.2f} .. {max(vs):+.2f}  (n=12..30, {len(vs)} points)")
print("\nwing points (|t| in [1.5,3.2]):")
for n,(k,prof) in sorted(PROF.items()):
    rstar=k*k/n; sd=math.sqrt(k*k*(n-k)**2/(n*n*(n-1)))
    for r in sorted(prof):
        t=(r-rstar)/sd
        if 1.5<=abs(t)<=3.2:
            print(f"  n={n:3d} r={r:3d} t={t:+.2f} rho={prof[r]:10.3f} (rho-1)sqrt(n)={(prof[r]-1)*math.sqrt(n):+9.2f}")
json.dump({"centre":cen}, open("logs/r1619b_profile.json","w",encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved logs/r1619b_profile.json")
