"""R2462b: two-sided canonical repair rule for B* and injectivity test."""
import json, itertools, random, sys, time
from collections import defaultdict
import suffix_injection as S


def canonical_move(n, u, v, w, F, G, parF, parG):
    """Return ('w', R_edges) or ('v', R_edges) or (None, reason)."""
    pv = S.path_in_forest(G, n, v, w)
    if pv is None:
        return None, None, "no path"
    verts, eids = pv
    L = [S.find(parF, x) for x in verts]
    lu, lv, lw = S.find(parF, u), S.find(parF, v), S.find(parF, w)
    m = len(verts) - 1
    # w-side: largest j<m with L[j] in {lu,lv}, L[j..m] pairwise distinct
    for j in range(m - 1, -1, -1):
        if L[j] in (lu, lv):
            seg = L[j:]
            if len(set(seg)) == len(seg):
                return "w", [G[k] for k in eids[j:]], j
    # v-side: smallest j>=1 with L[j]==lw, L[0..j] pairwise distinct
    for j in range(1, m + 1):
        if L[j] == lw:
            seg = L[:j + 1]
            if len(set(seg)) == len(seg):
                return "v", [G[k] for k in eids[:j]], j
    return None, None, ("blocked", L)


def analyse2(n, u, v, w, edges, rec):
    st = dict(tau=0, A=0, B=0, Bstar=0, wmove=0, vmove=0, blocked=0, badland=0)
    images = defaultdict(list)
    blocked_ex = []
    for F, G in S.enumerate_splits(edges):
        parF = S.Multi(n, F).forest()
        parG = S.Multi(n, G).forest()
        if parF is None or parG is None:
            continue
        cF = S.cl_of(parF, u, v, w)
        cG = S.cl_of(parG, u, v, w)
        st["tau"] += S.phi(cF, cG)
        condA = (S.find(parF, u) != S.find(parF, v)) and (S.find(parG, v) != S.find(parG, w))
        if condA:
            st["A"] += 1
        if cF == "n":
            st["B"] += 1
        if cF == "n" and S.find(parG, v) == S.find(parG, w):
            st["Bstar"] += 1
            side, R, info = canonical_move(n, u, v, w, F, G, parF, parG)
            if side is None:
                st["blocked"] += 1
                if len(blocked_ex) < 2:
                    blocked_ex.append(dict(F=F, G=G, reason=info))
                continue
            Rp = []
            # identify by value+index: remove exactly the copies in R from G
            # R is a list of edge values; build remove-counter
            from collections import Counter
            cntR = Counter(R)
            Gp = []
            for e in G:
                if cntR[e] > 0:
                    cntR[e] -= 1
                else:
                    Gp.append(e)
            Fp = F + R
            parFp = S.Multi(n, Fp).forest()
            parGp = S.Multi(n, Gp).forest()
            ok = (parFp is not None and parGp is not None
                  and S.find(parFp, u) != S.find(parFp, v)
                  and S.find(parGp, v) != S.find(parGp, w)
                  and S.cl_of(parFp, u, v, w) != "n")
            if not ok:
                st["badland"] += 1
                if len(blocked_ex) < 2:
                    blocked_ex.append(dict(F=F, G=G, side=side, R=R, cause="badland"))
                continue
            st[side + "move"] += 1
            key = (tuple(sorted(Fp)), tuple(sorted(Gp)))
            images[key].append((tuple(sorted(F)), tuple(sorted(G))))
    coll = {k: v for k, v in images.items() if len(v) > 1}
    st["collisions"] = len(coll)
    st["distinct_images"] = len(images)
    if coll:
        k, v = list(coll.items())[0]
        st["collision_witness"] = [list(k[0]), list(k[1]), [list(x) for x in v]]
    if blocked_ex:
        st["blocked_examples"] = blocked_ex
    assert 2 * (st["A"] - st["B"]) == st["tau"]
    rec.append(dict(n=n, u=u, v=v, w=w, m=len(edges), **st))


def simple_graphs(n, mlo, mhi):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for m in range(mlo, mhi + 1):
        for combo in itertools.combinations(pairs, m):
            par = list(range(n))
            for p in combo:
                S.union(par, *p)
            if len({S.find(par, x) for x in range(n)}) == 1:
                yield list(combo)


def main():
    random.seed(2462)
    recs = []
    for n in (3, 4):
        for edges in S.multigraphs(n, 2 * n - 2, 2):
            for (u, v, w) in [(a, b, c) for a in range(n) for b in range(n)
                              for c in range(n) if len({a, b, c}) == 3 and a < c]:
                analyse2(n, u, v, w, edges, recs)
    print("n<=4 done", len(recs), flush=True)
    for edges in simple_graphs(5, 4, 8):
        for (u, v, w) in [(a, b, c) for a in range(5) for b in range(5)
                          for c in range(5) if len({a, b, c}) == 3 and a < c]:
            analyse2(5, u, v, w, edges, recs)
    print("n=5 simple done", len(recs), flush=True)
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for _ in range(400):
        mults = [random.choice([0, 0, 1, 1, 2]) for _ in pairs5]
        e = []
        for p, k in zip(pairs5, mults):
            e += [p] * k
        if 4 <= len(e) <= 8:
            for (u, v, w) in [(a, b, c) for a in range(5) for b in range(5)
                              for c in range(5) if len({a, b, c}) == 3 and a < c]:
                analyse2(5, u, v, w, e, recs)
    print("n=5 mult done", len(recs), flush=True)
    named = {}
    named["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    e = [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)] + \
        [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    named["Petersen"] = (10, sorted(tuple(sorted(x)) for x in e))
    named["theta223"] = (6, [(0, 1), (1, 3), (0, 2), (2, 3), (0, 4), (4, 5), (5, 3)])
    named["K4+2"] = (4, [(0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    named["C6+2ch"] = (6, [(i, (i + 1) % 6) for i in range(6)] + [(0, 3), (1, 4)])
    named["dumbbell"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4), (0, 4)])
    named["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    for name, (n, e) in named.items():
        tris = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
                if len({a, b, c}) == 3 and a < c]
        if n > 7:
            random.shuffle(tris)
            tris = tris[:40]
        for t in tris:
            analyse2(n, *t, e, recs)
        print("named", name, len(recs), flush=True)
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    g4 = 0
    for _ in range(150):
        mults = [random.choice([0, 0, 0, 1, 1, 2]) for _ in pairs6]
        e = []
        for p, k in zip(pairs6, mults):
            e += [p] * k
        if 5 <= len(e) <= 10:
            g4 += 1
            for (u, v, w) in [(a, b, c) for a in range(6) for b in range(6)
                              for c in range(6) if len({a, b, c}) == 3 and a < c]:
                analyse2(6, u, v, w, e, recs)
    print("n=6 mult", g4, len(recs), flush=True)
    summary = dict(records=len(recs),
                   tau_neg=sum(1 for r in recs if r["tau"] < 0),
                   Bstar=sum(r["Bstar"] for r in recs),
                   wmove=sum(r["wmove"] for r in recs),
                   vmove=sum(r["vmove"] for r in recs),
                   blocked=sum(r["blocked"] for r in recs),
                   badland=sum(r["badland"] for r in recs),
                   collision_recs=sum(1 for r in recs if r["collisions"] > 0),
                   max_collision=max([r["collisions"] for r in recs], default=0))
    print(json.dumps(summary, indent=2))
    out = dict(summary=summary,
               collision_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m", "collisions")}
                                  | {"witness": r.get("collision_witness")}
                                  for r in recs if r["collisions"] > 0][:5],
               blocked_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m")}
                                | {"ex": r.get("blocked_examples")}
                                for r in recs if r["blocked"] > 0][:5],
               badland_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m")}
                                | {"ex": r.get("blocked_examples")}
                                for r in recs if r["badland"] > 0][:5])
    with open("r2462_two_sided.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
