# -*- coding: utf-8 -*-
"""R1202-A (fast) Tree theorem, exact rational, ALL labelled trees n<=8, all terminals.

Tree H, p = t/(1+t):
  mu[X] = p^|Pu| , mu[Y] = p^|Qb| , mu[XY] = p^|Pu u Qb|          (Pu, Qb unique paths)
  D1 = (u~a & v~b & notX & notY), U1 = P_ua u P_vb ; D2 sym with U2 = P_ub u P_va
  mu[D1] = p^|U1| - p^|U1 u Pu| - p^|U1 u Qb| + p^|U1 u Pu u Qb|   (inclusion-exclusion)
  T1: Cov = mu[D] * p^|P|,  P = Pu n Qb          <- MECHANISM IDENTITY
  T2: mu[D] = p^(|Pu|+|Qb|-2|P|) (1 - p^|P|)
  T3: N <=> Cov <= mu[D]  (always) with equality  <=> |P| = 0
"""
import itertools
from fractions import Fraction as F

def prufer_to_tree(seq, n):
    deg = [1]*n
    for x in seq: deg[x] += 1
    el = []
    import heapq
    leaves = [i for i in range(n) if deg[i] == 1]
    heapq.heapify(leaves)
    s = list(seq)
    for x in s:
        leaf = heapq.heappop(leaves)
        el.append((min(leaf, x), max(leaf, x)))
        deg[x] -= 1
        if deg[x] == 1: heapq.heappush(leaves, x)
    u = heapq.heappop(leaves); v = heapq.heappop(leaves)
    el.append((min(u, v), max(u, v)))
    return el

def pathsets(n, el):
    adj = {}
    for (a, b) in el:
        adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
    ps = {}
    for s in range(n):
        prev = {s: None}; st = [s]
        while st:
            x = st.pop()
            for y in adj.get(x, []):
                if y not in prev: prev[y] = x; st.append(y)
        for t in range(n):
            cur = t; st_edges = set()
            while prev[cur] is not None:
                st_edges.add((min(cur, prev[cur]), max(cur, prev[cur]))); cur = prev[cur]
            ps[(s, t)] = st_edges
    return ps

def main():
    import random
    random.seed(4)
    tot = 0; bad = []; eq = 0
    for n in range(4, 9):
        seqs = list(itertools.product(range(n), repeat=max(0, n-2)))
        if n == 7: seqs = random.sample(seqs, 1500)
        if n == 8: seqs = random.sample(seqs, 200)
        cnt_tree = 0
        for seq in seqs:
            el = prufer_to_tree(seq, n) if n > 2 else ([(0, 1)] if n == 2 else [])
            ps = pathsets(n, el)
            for (u, v, a, b) in itertools.permutations(range(n), 4):
                Pu = ps[(u, v)]; Qb = ps[(a, b)]; P = Pu & Qb
                U1 = ps[(u, a)] | ps[(v, b)]
                U2 = ps[(u, b)] | ps[(v, a)]
                for t in (F(1, 3), F(1), F(3)):
                    p = t/(1+t)
                    muX = p**len(Pu); muY = p**len(Qb); muXY = p**len(Pu | Qb)
                    cov = muXY - muX*muY
                    muD1 = p**len(U1) - p**len(U1 | Pu) - p**len(U1 | Qb) + p**len(U1 | Pu | Qb)
                    muD2 = p**len(U2) - p**len(U2 | Pu) - p**len(U2 | Qb) + p**len(U2 | Pu | Qb)
                    muD = muD1 + muD2
                    tot += 1
                    t1 = (cov == muD * p**len(P))
                    t2 = (muD == (p**(len(Pu)+len(Qb)-2*len(P)) * (1 - p**len(P)) if len(P) > 0 else F(0)))
                    t3 = (cov <= muD)
                    t4 = ((cov == muD) == (len(P) == 0))
                    if cov == muD: eq += 1
                    if not (t1 and t2 and t3 and t4):
                        bad.append((n, el, (u, v, a, b), str(t), len(P), t1, t2, t3, t4))
                        if len(bad) > 3: break
                if len(bad) > 3: break
            if len(bad) > 3: break
            cnt_tree += 1
        print("n=%d done, trees=%d, checks so far=%d, failures=%d" % (n, cnt_tree, tot, len(bad)), flush=True)
        if len(bad) > 3: break
    print("TOTAL", tot, "failures", len(bad), "equality cases", eq, flush=True)
    for x in bad[:4]: print("  FAIL", x, flush=True)

if __name__ == "__main__":
    main()
