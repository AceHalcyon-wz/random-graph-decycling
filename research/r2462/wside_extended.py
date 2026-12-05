"""R2462c: w-side-only suffix injection on extended families (exact stats)."""
import json, itertools, random
from collections import defaultdict, Counter
import suffix_injection as S


def wside_move(n, u, v, w, G, parF):
    pv = S.path_in_forest(G, n, v, w)
    if pv is None:
        return None, None
    verts, eids = pv
    L = [S.find(parF, x) for x in verts]
    lu, lv = S.find(parF, u), S.find(parF, v)
    m = len(verts) - 1
    for j in range(m - 1, -1, -1):
        if L[j] in (lu, lv):
            seg = L[j:]
            if len(set(seg)) == len(seg):
                return [G[k] for k in eids[j:]], j
    return None, None


def run(n, u, v, w, edges, rec):
    st = dict(tau=0, A=0, B=0, Bstar=0, valid=0, blocked=0, badland=0)
    images = defaultdict(list)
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
            R, j = wside_move(n, u, v, w, G, parF)
            if R is None:
                st["blocked"] += 1
                continue
            cnt = Counter(R)
            Gp = []
            for e in G:
                if cnt[e] > 0:
                    cnt[e] -= 1
                else:
                    Gp.append(e)
            Fp = F + R
            pFp = S.Multi(n, Fp).forest()
            pGp = S.Multi(n, Gp).forest()
            if not (pFp and pGp and S.find(pFp, u) != S.find(pFp, v)
                    and S.find(pGp, v) != S.find(pGp, w)
                    and S.cl_of(pFp, u, v, w) != "n"):
                st["badland"] += 1
                continue
            st["valid"] += 1
            images[(tuple(sorted(Fp)), tuple(sorted(Gp)))].append((tuple(sorted(F)), tuple(sorted(G)))) 
    st["collisions"] = sum(1 for k, v in images.items() if len(v) > 1)
    st["images"] = len(images)
    if st["collisions"]:
        k, v = [(k, v) for k, v in images.items() if len(v) > 1][0]
        st["witness"] = [list(k[0]), list(k[1]), [list(x) for x in v[:4]]]
    assert 2 * (st["A"] - st["B"]) == st["tau"] and st["tau"] >= 0
    rec.append(dict(n=n, u=u, v=v, w=w, m=len(edges), **st))


def tris(n):
    return [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
            if len({a, b, c}) == 3 and a < c]


def main():
    random.seed(2462)
    recs = []
    # n=3,4 exhaustive mult<=2
    for n in (3, 4):
        for e in S.multigraphs(n, 2 * n - 2, 2):
            for t in tris(n):
                run(n, *t, e, recs)
    # n=5 all simple, m=4..8
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for m in range(4, 9):
        for combo in itertools.combinations(pairs, m):
            par = list(range(5))
            for p in combo:
                S.union(par, *p)
            if len({S.find(par, x) for x in range(5)}) == 1:
                for t in tris(5):
                    run(5, *t, list(combo), recs)
    # n=5 random mult
    for _ in range(500):
        mults = [random.choice([0, 0, 1, 1, 2]) for _ in pairs]
        e = []
        for p, k in zip(pairs, mults):
            e += [p] * k
        if 4 <= len(e) <= 9:
            for t in tris(5):
                run(5, *t, e, recs)
    # named
    named = {
        "K33": (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        "theta223": (6, [(0, 1), (1, 3), (0, 2), (2, 3), (0, 4), (4, 5), (5, 3)]),
        "K4+2": (4, [(0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        "C6+2ch": (6, [(i, (i + 1) % 6) for i in range(6)] + [(0, 3), (1, 4)]),
        "dumbbell": (5, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4), (0, 4)]),
        "K5": (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        "K4+2x2": (4, [(0, 1), (0, 1), (2, 3), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3)]),
    }
    for name, (n, e) in named.items():
        for t in tris(n):
            run(n, *t, e, recs)
    # n=6 random mult
    p6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    for _ in range(160):
        mults = [random.choice([0, 0, 0, 1, 1, 2]) for _ in p6]
        e = []
        for p, k in zip(p6, mults):
            e += [p] * k
        if 5 <= len(e) <= 10:
            for t in tris(6):
                run(6, *t, e, recs)
    # Petersen (sampled triples)
    e = [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)] + \
        [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    e = sorted(tuple(sorted(x)) for x in e)
    tt = tris(10)
    random.shuffle(tt)
    for t in tt[:60]:
        run(10, *t, e, recs)
    s = dict(records=len(recs), tau_neg=sum(1 for r in recs if r["tau"] < 0),
             Bstar=sum(r["Bstar"] for r in recs), valid=sum(r["valid"] for r in recs),
             blocked=sum(r["blocked"] for r in recs), badland=sum(r["badland"] for r in recs),
             collision_recs=sum(1 for r in recs if r["collisions"] > 0),
             max_collision=max([r["collisions"] for r in recs], default=0),
             images=sum(r["images"] for r in recs))
    print(json.dumps(s, indent=2))
    out = dict(summary=s,
               collision_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m", "collisions")}
                                  | {"witness": r.get("witness")}
                                  for r in recs if r["collisions"] > 0][:5])
    with open("r2462_wside_extended.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
