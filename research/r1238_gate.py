import itertools as it
from fractions import Fraction as F
from collections import Counter

n = 5
ED = list(it.combinations(range(n), 2)); m = len(ED)
EIDX = {e: j for j, e in enumerate(ED)}

def pf(verts, mask):
    par = {v: v for v in verts}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for (a, b) in ED:
        if a in par and b in par and (mask >> EIDX[(a, b)]) & 1:
            ra, rb = find(a), find(b)
            if ra != rb: par[ra] = rb
    ev, vv = Counter(), Counter()
    for v in verts: vv[find(v)] += 1
    for (a, b) in ED:
        if a in par and b in par and (mask >> EIDX[(a, b)]) & 1: ev[find(a)] += 1
    return all(ev[c] <= vv[c] for c in vv)

ps = [F(1, 10), F(1, 4), F(1, 2), F(3, 4), F(9, 10)]
print("n=5, 全部 1024 图, 精确有理数")
print("(A) 集体恒等式      E[sum_A h(A)]  ?=  (n-k)*BO_k*E[N_k]")
print("(B) 比率形式(错误)  E[bar h_k]     ?=  (n-k)*BO_k")
okA = okB = True
for k in range(1, n + 1):
    BO = [(1 - p) ** k + k * p * (1 - p) ** (k - 1) for p in ps]
    sumH = [F(0)] * len(ps); EN = [F(0)] * len(ps); barH = [F(0)] * len(ps)
    for gmask in range(1 << m):
        ne = bin(gmask).count("1")
        A = [c for c in it.combinations(range(n), k) if pf(c, gmask)]
        if not A: continue
        hsum = sum(1 for verts in A for v in range(n) if v not in set(verts)
                   and sum(1 for u in verts if (gmask >> EIDX[(min(u, v), max(u, v))]) & 1) <= 1)
        for i, p in enumerate(ps):
            w = (p ** ne) * ((1 - p) ** (m - ne))
            sumH[i] += w * hsum; EN[i] += w * len(A); barH[i] += w * F(hsum, len(A))
    tA = [(n - k) * b * e for b, e in zip(BO, EN)]
    tB = [(n - k) * b for b in BO]
    a_ok = max(abs(x - y) for x, y in zip(sumH, tA)) == 0
    b_ok = max(abs(x - y) for x, y in zip(barH, tB)) == 0
    okA &= a_ok; okB &= b_ok
    print("k=%d  (A)%s  (B)%s   实测E[barh]=%s  预测=%s"
          % (k, "PASS" if a_ok else "FAIL", "PASS" if b_ok else "FAIL",
             ["%.4f" % float(x) for x in barH], ["%.4f" % float(x) for x in tB]))
print("GATE-A(集体恒等式):", "PASS" if okA else "FAIL")
print("GATE-B(比率形式)  :", "PASS" if okB else "FAIL  <-- 期望的失败；反例 k=4")
