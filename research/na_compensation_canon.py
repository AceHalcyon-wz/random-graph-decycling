# -*- coding: utf-8 -*-
"""R1196-B  canonical surgery rules for the residual region BAD x XY.
Test: which deterministic rule makes the full map BAD x All -> notX x notY injective?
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

def path_edges(el, mask, s, t):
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
        self.fs = []
        for mask in range(1 << len(el)):
            c = comps(n, el, mask)
            if c is not None: self.fs.append(mask)
        self.X = {}; self.Y = {}; self.cl = {}
        for m in self.fs:
            c = comps(n, el, m)
            self.X[m] = c[u] == c[v]; self.Y[m] = c[a] == c[b]
            cross = (c[u] == c[a] and c[v] == c[b]) or (c[u] == c[b] and c[v] == c[a])
            self.cl[m] = "XY" if (self.X[m] and self.Y[m]) else ("Xo" if self.X[m] else
                          ("Yo" if self.Y[m] else ("D" if cross else "BAD")))
        self.BAD = [m for m in self.fs if self.cl[m] == "BAD"]
        self.key = lambda m: (bin(m).count("1"), m)

    def valid(self, A, B):
        return (not self.X[A]) and (not self.Y[B])

    def surgery(self, fm, gm, prefer_option2=True):
        """return list of valid targets (A,B) with weight preserved, canonical order."""
        out = []
        P = path_edges(self.el, gm, self.u, self.v)
        Q = path_edges(self.el, gm, self.a, self.b)
        # option 2: A = F+r in notX, B = G-r in notY   (r on a-b path)
        for r in Q:
            if fm >> r & 1: continue
            c2 = comps(self.n, self.el, fm | (1 << r))
            if c2 is None: continue
            if c2[self.u] != c2[self.v]: out.append((fm | (1 << r), gm & ~(1 << r)))
        # option 1: A = G-r in notX, B = F+r in notY   (r on u-v path)
        for r in P:
            if fm >> r & 1: continue
            c2 = comps(self.n, self.el, fm | (1 << r))
            if c2 is None: continue
            if c2[self.a] != c2[self.b]: out.append((gm & ~(1 << r), fm | (1 << r)))
        return out

    def run(self, rule):
        img = {}; coll = []; sfail = 0
        for fm in self.BAD:
            for gm in self.fs:
                tgt = None
                if rule == "R1":   # branches then surgery opt2-prefer
                    if not self.X[gm]: tgt = (gm, fm)
                    elif not self.Y[gm]: tgt = (fm, gm)
                    else:
                        cand = self.surgery(fm, gm)
                        tgt = cand[0] if cand else None
                elif rule == "R3":  # canonical min target over all legal moves
                    cand = []
                    if not self.X[gm]: cand.append((gm, fm))
                    if not self.Y[gm]: cand.append((fm, gm))
                    cand += self.surgery(fm, gm)
                    cand = [t for t in cand if self.valid(*t)]
                    tgt = min(cand, key=lambda t: (self.key(t[0]), self.key(t[1]))) if cand else None
                elif rule == "R1b":  # like R1 but with swap/identity separated by key order
                    if not self.X[gm] and (not self.Y[gm] or self.key(gm) > self.key(fm)):
                        tgt = (gm, fm)
                    elif not self.Y[gm]:
                        tgt = (fm, gm)
                    else:
                        cand2 = [t for t in self.surgery(fm, gm) if self.valid(*t)]
                        pref = [t for t in cand2 if self.cl[t[0]] != "BAD"]
                        tgt = (pref or cand2)[0] if cand2 else None
                if tgt is None: sfail += 1; continue
                A, B = tgt
                if not self.valid(A, B): sfail += 1; continue
                if (A, B) in img: coll.append((img[(A, B)], (fm, gm), (A, B)))
                else: img[(A, B)] = (fm, gm)
        return coll, sfail, len(img)

def main():
    random.seed(3)
    rules = ["R1", "R1b", "R3"]
    res = {r: [0, 0, 0, 0] for r in rules}   # collisions, sfail, cases, samples
    wit = {r: [] for r in rules}
    cases = []
    for n in (4, 5):
        ap = list(itertools.combinations(range(n), 2))
        gm_ = list(range(1 << len(ap)))
        if n == 5: gm_ = random.sample(gm_, 120)
        for mask in gm_:
            el = [ap[i] for i in range(len(ap)) if mask >> i & 1]
            pm = list(itertools.permutations(range(n), 4))
            if n == 5: pm = random.sample(pm, 6)
            for (u, v, a, b) in pm:
                if tuple(sorted((a, b))) in el: continue
                cases.append((n, el, u, v, a, b))
    for n in (6, 7):
        ap = list(itertools.combinations(range(n), 2))
        for _ in range(150):
            p = random.choice([0.3, 0.5, 0.7, 1.0])
            el = [e for e in ap if random.random() < p]
            u, v, a, b = random.sample(range(n), 4)
            if tuple(sorted((a, b))) in el: continue
            cases.append((n, el, u, v, a, b))
    print("cases:", len(cases), flush=True)
    for i, cs in enumerate(cases):
        c = Case(*cs)
        for r in rules:
            coll, sf, nimg = c.run(r)
            res[r][0] += len(coll); res[r][1] += sf; res[r][2] += 1
            if coll and len(wit[r]) < 3: wit[r].append((cs, coll[0]))
        if i % 300 == 0: print(i, res, flush=True)
    for r in rules:
        print(r, "collisions=%d sfail=%d cases=%d" % (res[r][0], res[r][1], res[r][2]), flush=True)
        if wit[r]: print("   witness:", wit[r][0], flush=True)

if __name__ == "__main__":
    main()
