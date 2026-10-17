# -*- coding: utf-8 -*-
"""
R1427 -- extract the canonical pairing rules behind the R1426 matching.

For every (config, j, mu) context and every negative cell (eta=-1):
  * depth-1 candidates in priority order [swap, s1, s2, H_0..H_{k-1}]:
    record (neg-sig, move, tgt-sig, tgt-eta) of the FIRST candidate with
    eta >= +1; check validity (target exists in c00).
  * if none: depth-2 words in BFS order; record the word type.
  * canonical map = first-found target; verify injectivity (capacity-aware)
    and report collisions.

Aggregation: rule table (neg-sig -> move-class, tgt-sig) with counts.

Usage: python research/r1427_eta_rules.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter, deque

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    rules = Counter()

    def forest_ok(mask, edges):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (uu, vv) in enumerate(edges):
            if mask >> i & 1:
                r1, r2 = find(uu), find(vv)
                if r1 == r2:
                    return False
                par[r1] = r2
        return True

    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    c00 = cls.get((0, 0), [])
                    if not c00:
                        continue
                    m10d = {(x, y): v for (x, y, v) in cls.get((1, 0), [])}
                    m01d = {(x, y): v for (x, y, v) in cls.get((0, 1), [])}
                    m11d = {(x, y): v for (x, y, v) in cls.get((1, 1), [])}
                    cells = [(mf, mg) for (mf, mg, v) in c00]
                    cellset = set(cells)

                    def eta_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        V10 = m10d.get((mf2, mg), 0) if ef else 0
                        V01 = m01d.get((mf, mg2), 0) if eg else 0
                        V11 = m11d.get((mf2, mg2), 0) if efg else 0
                        return V10 + V01 - V11

                    def sig_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        q10 = (m10.type_f(edges, mf2, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg, n, g, a, b)) if ef else None
                        q01 = (m10.type_f(edges, mf, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg2, n, g, a, b)) if eg else None
                        q11 = (m10.type_f(edges, mf2, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg2, n, g, a, b)) if efg else None
                        return (q10, q01, q11)

                    def moves_of(c):
                        """list of (word, target) elementary moves in priority."""
                        mf, mg = c
                        out = []
                        out.append(("sw", (mg, mf)))
                        for si in (mk - 2, mk - 1):
                            if (mf >> si) & 1:
                                mf2, mg2 = mf & ~(1 << si), mg | (1 << si)
                            else:
                                mf2, mg2 = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(mf2, edges) and forest_ok(mg2, edges):
                                tag = "s1" if si == mk - 2 else "s2"
                                out.append((tag, (mf2, mg2)))
                        for i2 in range(k):
                            if i2 == jj:
                                continue
                            a2, b2 = (mf >> i2) & 1, (mg >> i2) & 1
                            if a2 + b2 != 1:
                                continue
                            if a2:
                                mf2, mg2 = mf & ~(1 << i2), mg | (1 << i2)
                            else:
                                mf2, mg2 = mf | (1 << i2), mg & ~(1 << i2)
                            if forest_ok(mf2, edges) and forest_ok(mg2, edges):
                                out.append(("H%d" % i2, (mf2, mg2)))
                        return [(w, t) for (w, t) in out if t in cellset]

                    eta = {c: eta_of(c) for c in cells}
                    negs = [c for c in cells if eta[c] == -1]
                    if not negs:
                        continue
                    # canonical first-found map, capacity-aware greedy
                    supply = Counter()
                    for c in cells:
                        if eta[c] >= 1:
                            supply[c] = eta[c]
                    claimed = Counter()
                    for c in negs:
                        tgt = None
                        word = None
                        for w, t in moves_of(c):
                            if eta[t] >= 1 and claimed[t] < supply[t]:
                                tgt, word = t, w
                                break
                        if tgt is None:
                            # depth 2 BFS in move order
                            seen = {c}
                            fr = deque([(c, 0, "")])
                            found = None
                            while fr and not found:
                                cur, d2, pre = fr.popleft()
                                if d2 == 2:
                                    continue
                                for w, t in moves_of(cur):
                                    if t in seen:
                                        continue
                                    seen.add(t)
                                    nw = pre + "+" + w
                                    if eta[t] >= 1 and \
                                            claimed[t] < supply[t]:
                                        found = (t, nw)
                                        break
                                    fr.append((t, d2 + 1, nw))
                            if found:
                                tgt, word = found
                        stat["negs"] += 1
                        if tgt is None:
                            stat["unmatched_canonical"] += 1
                            continue
                        claimed[tgt] += 1
                        stat["matched_canonical"] += 1
                        stat["word_" + word] += 1
                        rules[(tuple(map(str, sig_of(c))), word,
                               tuple(map(str, sig_of(tgt))),
                               eta[tgt])] += 1
    print("== R1427 canonical eta rules (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== top rules (neg-sig, word, tgt-sig, tgt-eta) : count ==")
    for r, c in rules.most_common(40):
        print("   R", c, r)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
