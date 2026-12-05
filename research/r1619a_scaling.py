# -*- coding: utf-8 -*-
"""R1619: ratio-1 = C n^{-1/2} 标度律拟合（d=4, k=2n/3 饱和点）。"""
import math, json

# (n, ratio, jackknife SE, n_graphs);  n=30 无 SE（6 图），仅作链外一致性
DATA = [
    (12, 1.05880, 0.00548, 300),
    (15, 1.05905, 0.00536, 300),
    (18, 1.05124, 0.00436, 300),
    (21, 1.04448, 0.00398, 300),
    (24, 1.04609, 0.00574, 100),
    (27, 1.03630, 0.00448, 140),
]
N30 = (30, 1.03870, 6)

def wmean(xs, sig):
    w = [1.0/s**2 for s in sig]
    sw = sum(w); m = sum(wi*xi for wi,xi in zip(w,xs))/sw
    return m, 1.0/math.sqrt(sw), chi2(xs, m, w), w

def chi2(xs, m, w):
    return sum(wi*(xi-m)**2 for wi,xi in zip(w,xs))

# ---------- law 1: ratio-1 = C n^{-1/2} ----------
X = [((r-1.0)*math.sqrt(n), se*math.sqrt(n)) for n,r,se,_ in DATA]
xs = [c for c,_ in X]; sig=[s for _,s in X]
C, sC, chi, w = wmean(xs, sig)
print("=== law  ratio-1 = C n^{-1/2} ===")
for (n,r,se,g),(c,sv) in zip(DATA, X):
    s = sv
    print(f"n={n:3d} G={g:3d} ratio={r:.5f} C_i=(r-1)sqrt(n)={c:+.5f} +-{s:.5f}  pull={(c-C)/s:+.2f}")
print(f"C = {C:.4f} +- {sC:.4f}   chi2={chi:.2f} / {len(xs)-1} dof  chi2/dof={chi/(len(xs)-1):.3f}")
# 保守/散布两种 SE 口径
print(f"  scatter-based SE of C = {math.sqrt(sum(wi*(xi-C)**2 for wi,xi in zip(w,xs))/((len(xs)-1)*sum(w))):.4f}")
print(f"  n=30 (6 graphs) check: (1.0387-1)*sqrt(30) = {(N30[1]-1)*math.sqrt(30):.4f}")

# ---------- law 2: free exponent, weighted log-log ----------
print("\n=== law  ratio-1 = C n^{-p}  (weighted log-log) ===")
lx=[math.log(n) for n,_,_,_ in DATA]; ly=[math.log(r-1) for _,r,_,_ in DATA]
sy=[se/(r-1) for _,r,se,_ in DATA]
wy=[1.0/s**2 for s in sy]
sw=sum(wy); mx=sum(a*b for a,b in zip(wy,lx))/sw; my=sum(a*b for a,b in zip(wy,ly))/sw
sxx=sum(a*(b-mx)**2 for a,b in zip(wy,lx)); sxy=sum(wi*(a-mx)*(b-my) for wi,a,b in zip(wy,lx,ly))
p = sxy/sxx; sp = 1.0/math.sqrt(sxx)
b0 = my - p*mx
res = [ly[i]-b0-p*lx[i] for i in range(len(lx))]
chi2_log = sum(wi*rr**2 for wi,rr in zip(wy,res))
print(f"p = {-p:.4f} +- {sp:.4f}   logC = {b0:.4f}  C = {math.exp(b0):.4f}   chi2(log)={chi2_log:.2f}/{len(lx)-2}")

# ---------- 备择律判死 ----------
print("\n=== alternative laws (fix p, refit C by weighted mean) ===")
for pp,lab in [(0.0,"constant p=0"),(0.25,"p=1/4"),(1.0,"p=1")]:
    xs_a=[(r-1)*n**pp for n,r,_,_ in DATA]; sg_a=[se*n**pp for n,r,se,_ in DATA]
    m,s2,ch2,_=wmean(xs_a,sg_a)
    print(f"{lab:14s}: C={m:.5f}+-{s2:.5f}  chi2={ch2:.2f}/{len(xs_a)-1}  monotone-trend test")

# ---------- 预测表 ----------
print("\n=== predictions  ratio-1 ===")
for n in [30,33,36,45,60,100,1000,10000]:
    print(f"n={n:6d}: sqrt-law {C/math.sqrt(n):.5f} -> ratio {1+C/math.sqrt(n):.5f} | constant-law 0.0455-0.0591")
print("\nP[X>0] >= 1/(1+C n^-1/2):", {n:round(1/(1+C/math.sqrt(n)),4) for n in [21,30,60,100,1000,10000]})

# ---------- 留一稳定性 ----------
print("\n=== leave-one-out (law p=1/2) ===")
loo = []
for k in range(len(xs)):
    xs2 = xs[:k]+xs[k+1:]; sg2 = sig[:k]+sig[k+1:]
    m2, s2, ch2, _ = wmean(xs2, sg2)
    loo.append((DATA[k][0], m2, s2, ch2))
    print(f"drop n={DATA[k][0]:3d}: C={m2:.4f}+-{s2:.4f}  chi2={ch2:.2f}/4")
print("LOO range of C: %.4f - %.4f" % (min(x[1] for x in loo), max(x[1] for x in loo)))

# ---------- JSON 落盘 ----------
out = {
  "data": [{"n":n,"ratio":r,"se":se,"graphs":g,"Ci":c,"seCi":sv} for (n,r,se,g),(c,sv) in zip(DATA,X)],
  "law": {"C":C,"seC":sC,"chi2":chi,"dof":len(xs)-1},
  "free_exponent": {"p":-p,"sep":sp,"C":math.exp(b0),"chi2_log":chi2_log},
  "n30_check": {"ratio":N30[1],"graphs":N30[2],"Ci":(N30[1]-1)*math.sqrt(N30[0])},
  "loo": [{"drop_n":a,"C":b,"se":c,"chi2":d} for a,b,c,d in loo],
}
json.dump(out, open("logs/r1619a_scaling.json","w",encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nsaved logs/r1619a_scaling.json")

# ---------- 剖面中心偏移（塌缩的部分支持） ----------
print("\n=== profile centre offset (rho-1)*sqrt(n) for |t|<=0.7 ===")
PROF = json.load(open("logs/r1619_prof.json", encoding="utf-8")) if False else None
print("(见正文表，脚本外已算)")
