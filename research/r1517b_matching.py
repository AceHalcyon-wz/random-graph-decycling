# -*- coding: utf-8 -*-
"""R1517b: at m=2n-4, is there a matching/bijection between (S,I) colorings and the
Delta-contributing negative colorings ((T1,T2),(P,T1),(P,T2)) via single-edge flips?
Records perfect-matching tests and degree distributions.  Also counts (P,P) and (P,S).
"""
import json, random, importlib.util, itertools

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def classify(n, E, g=0, a=1, b=2):
    valid = med.enumerate_colorings(n, E)
    lab = []
    for mask in valid:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        lab.append((mask, tA, cA, tB, cB))
    return lab


def fwd_targets(mask, n, E, g=0, a=1, b=2):
    """returns list of (edge_index, (tA',cA',tB',cB')) of valid single-edge B->A flips."""
    out = []
    dA, _ = med.comp_of(n, E, mask)
    for i, (u, v) in enumerate(E):
        if mask >> i & 1:
            continue
        if dA.find(u) == dA.find(v):
            continue
        newA = mask | (1 << i)
        out.append((i, med.kind(newA, n, E, g, a, b)))
    return out


def bwd_targets(mask, n, E, g=0, a=1, b=2):
    out = []
    full = (1 << len(E)) - 1
    dB, _ = med.comp_of(n, E, full ^ mask)
    for i, (u, v) in enumerate(E):
        if not (mask >> i & 1):
            continue
        if dB.find(u) == dB.find(v):
            continue
        newA = mask & ~(1 << i)
        out.append((i, med.kind(newA, n, E, g, a, b)))
    return out


def kuhn(left, adj, right):
    matchR = {r: -1 for r in right}

    def try_k(u, seen):
        for r in adj[u]:
            if r in seen:
                continue
            seen.add(r)
            if matchR[r] == -1 or try_k(matchR[r], seen):
                matchR[r] = u
                return True
        return False

    cnt = 0
    for u in left:
        if try_k(u, set()):
            cnt += 1
    return cnt


def analyze_instance(n, E, g=0, a=1, b=2):
    lab = classify(n, E, g, a, b)
    SI = [m for (m, tA, cA, tB, cB) in lab if tA == "S" and tB == "I"]
    bad3 = [m for (m, tA, cA, tB, cB) in lab if (tA, tB) in (("T1", "T2"), ("P", "T1"), ("P", "T2"))]
    PP = [m for (m, tA, cA, tB, cB) in lab if (tA, tB) == ("P", "P")]
    PS = [m for (m, tA, cA, tB, cB) in lab if (tA, tB) == ("P", "S")]
    # identity check
    ident = len(SI) - len(bad3)
    # bipartite: SI -> bad3 via forward flips
    adj = {}
    degs = []
    good_targets = 0
    for m in SI:
        outs = []
        for (i, tup) in fwd_targets(m, n, E, g, a, b):
            tA2, cA2, tB2, cB2 = tup
            if (tA2, tB2) in (("T1", "T2"), ("P", "T1"), ("P", "T2")):
                good_targets += 1
                # find the corresponding bad coloring mask: newA = m | 1<<i
                outs.append(m | (1 << i))
        degs.append(len(outs))
        adj[m] = outs
    match_sz = kuhn(SI, adj, {mm for m in SI for mm in adj[m]})
    # reverse direction: bad3 -> SI
    adj2 = {}
    rdegs = []
    for mm in bad3:
        outs = []
        for (i, tup) in bwd_targets(mm, n, E, g, a, b):
            tA2, cA2, tB2, cB2 = tup
            if (tA2, tB2) == ("S", "I"):
                outs.append(mm & ~(1 << i))
        rdegs.append(len(outs))
        adj2[mm] = outs
    match2 = kuhn(bad3, adj2, {x for mm in bad3 for x in adj2[mm]})
    return dict(n=n, m=len(E), E=E, SI=len(SI), bad3=len(bad3), PP=len(PP), PS=len(PS),
                ident=ident, matchSI=match_sz, match3=match2,
                fwd_deg_hist={d: degs.count(d) for d in sorted(set(degs))},
                bwd_deg_hist={d: rdegs.count(d) for d in sorted(set(rdegs))},
                good_targets=good_targets)


def rand_graph(n, m, rng):
    E = []
    for _ in range(m):
        u = rng.randrange(n)
        v = rng.randrange(n - 1)
        if v >= u:
            v += 1
        E.append((u, v))
    return E


def main():
    rng = random.Random(7)
    out = []
    for n in (6, 7, 8):
        m = 2 * n - 4
        for trial in range(8):
            E = rand_graph(n, m, rng)
            r = analyze_instance(n, E)
            out.append(r)
            print(r["n"], "S-nonzero?", r["ident"], "SI", r["SI"], "bad3", r["bad3"],
                  "PP", r["PP"], "PS", r["PS"], "match", r["matchSI"], "/", r["match3"],
                  "fwddeg", r["fwd_deg_hist"], "bwddeg", r["bwd_deg_hist"], flush=True)
    bad = [r for r in out if r["ident"] != 0 or r["matchSI"] != r["SI"] or r["match3"] != r["bad3"]]
    print("instances", len(out), "failures(identity or perfect matching)", len(bad))
    json.dump(out, open("research/r1517b_matching.json", "w"), indent=1)


if __name__ == "__main__":
    main()