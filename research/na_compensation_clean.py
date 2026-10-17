# -*- coding: utf-8 -*-
"""R1201  residual region BAD x XY: "clean" surgery (both target coords outside BAD).
If clean surgery always exists, the surgery image is structurally disjoint from the
swap-lemma image (whose images always carry F in BAD), so the only residual difficulty
is surgery-vs-surgery injectivity.
"""
import itertools, random

def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]; x = p[x]
    return x

def comps(n, el, mask):
    p = list(range(n))
    for i, (a, b) in enumerate(el):
        if mask >> i & 1:
            ra, rb = find(p, a), find(p, b)
            if ra == rb: return None
            p[ra] = rb
    return [find(p, x) for x in range(n)]

def pedges(el, mask, s, t):
    adj = {}
    for i, (a, b) in enumerate(el):
        if mask >> i & 1:
            adj.setdefault(a, []).append((b, i)); adj.setdefault(b, []).append((a, i))
    prev = {s: (None, None)}; st = [s]
    while st:
        x = st.pop()
        for y, i in adj.get(x, []):
            if y not in prev:
                prev[y] = (x, i); st.append(y)
    if t not in prev: return []
    out = []; cur = t
    while prev[cur][1] is not None:
        out.append(prev[cur][1]); cur = prev[cur][0]
    return sorted(out)

class Case:
    def __init__(self, n, el, u, v, a, b):
        self.n, self.el, self.u, self.v, self.a, self.b = n, el, u, v, a, b
        self.fs = [m for m in range(1 << len(el)) if comps(n, el, m) is not None]
        self.X = {}; self.Y = {}; self.cl = {}
        for m in self.fs:
            c = comps(n, el, m)
            self.X[m] = c[u] == c[v]; self.Y[m] = c[a] == c[b]
            cross = (c[u] == c[a] and c[v] == c[b]) or (c[u] == c[b] and c[v] == c[a])
            self.cl[m] = "XY" if (self.X[m] and self.Y[m]) else ("Xo" if self.X[m] else
                          ("Yo" if self.Y[m] else ("D" if cross else "BAD")))
        self.BAD = [m for m in self.fs if self.cl[m] == "BAD"]
        self.XYl = [m for m in self.fs if self.cl[m] == "XY"]

    def valid(self, A, B):
        return (not self.X[A]) and (not self.Y[B])

    def surgery(self, fm, gm):
        """ordered candidate list of (A,B,kind) ; kind: 'clean1','clean2','o1','o2'."""
        P = pedges(self.el, gm, self.u, self.v)
        Q = pedges(self.el, gm, self.a, self.b)
        Ps, Qs = set(P), set(Q)
        out = []
        def try_o1(r, tag):
            if fm >> r & 1: return
            c2 = comps(self.n, self.el, fm | (1 << r))
            if c2 is None: return
            if c2[self.a] != c2[self.b]:
                out.append(((gm & ~(1 << r), fm | (1 << r)), tag))
        def try_o2(r, tag):
            if fm >> r & 1: return
            c2 = comps(self.n, self.el, fm | (1 << r))
            if c2 is None: return
            if c2[self.u] != c2[self.v]:
                out.append(((fm | (1 << r), gm & ~(1 << r)), tag))
        for r in P:
            if r not in Qs: try_o1(r, "clean1")
        for r in Q:
            if r not in Ps: try_o2(r, "clean2")
        for r in P: try_o1(r, "o1")
        for r in Q: try_o2(r, "o2")
        return out

def main():
    random.seed(5)
    cases = []
    for n in (4, 5):
        ap = list(itertools.combinations(range(n), 2))
        g = list(range(1 << len(ap)))
        if n == 5: g = random.sample(g, 100)
        for mask in g:
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            pm = list(itertools.permutations(range(n), 4))
            if n == 5: pm = random.sample(pm, 5)
            for (u, v, a, b) in pm:
                if tuple(sorted((a, b))) in el: continue
                cases.append((n, el, u, v, a, b))
    for n in (6, 7):
        ap = list(itertools.combinations(range(n), 2))
        for _ in range(120):
            p = random.choice([0.3, 0.5, 0.7, 1.0])
            el = [e for e in ap if random.random() < p]
            u, v, a, b = random.sample(range(n), 4)
            if tuple(sorted((a, b))) in el: continue
            cases.append((n, el, u, v, a, b))
    print("cases", len(cases), flush=True)
    tot = dict(noXY=0, pairs=0, clean_ok=0, any_ok=0, fail=0,
               collide=0, coll_vs_psi=0, mapped=0, clean_not_in_BAD=0)
    for i, cs in enumerate(cases):
        c = Case(*cs)
        if not c.XYl: tot["noXY"] += 1; continue
        img = {}
        cimg = {}
        for fm in c.BAD:
            for gm in c.fs:
                if gm not in c.XYl:               # --- swap/identity branch (lemma) ---
                    tgt = (gm, fm) if not c.X[gm] else (fm, gm)
                else:                              # --- surgery branch ---
                    tot["pairs"] += 1
                    cand = c.surgery(fm, gm)
                    clean = [t for t, tag in cand if tag.startswith("clean")
                             and c.cl[t[0]] != "BAD" and c.cl[t[1]] != "BAD"]
                    anyv = [t for t, tag in cand if c.valid(*t)]
                    if clean: tot["clean_ok"] += 1
                    if anyv: tot["any_ok"] += 1
                    else: tot["fail"] += 1; continue
                    tgt = (clean or anyv)[0]
                A, B = tgt
                if not c.valid(A, B): tot["fail"] += 1; continue
                tot["mapped"] += 1
                if c.cl[A] == "BAD" or c.cl[B] == "BAD":
                    if A in c.XYl or B in c.XYl: pass
                    tot["clean_not_in_BAD"] += 1
                k = (A, B)
                if k in img: tot["collide"] += 1
                else: img[k] = (fm, gm)
        if i % 200 == 0: print(i, tot, flush=True)
    print("FINAL", tot, flush=True)

if __name__ == "__main__":
    main()
