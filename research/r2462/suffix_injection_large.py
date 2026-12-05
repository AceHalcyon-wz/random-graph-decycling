"""R2462 driver: run the canonical-suffix injection test on larger families.

Families:
  F1 n=5 simple graphs, m<=8, all ordered triples (u<w)  [exhaustive]
  F2 n=5 multigraphs mult<=2, m<=8, random sample
  F3 named graphs n=6,7 with all/many triples
  F4 random multigraphs n=6, m<=10
"""
import json, itertools, random, sys, time
import suffix_injection as S


def run_family(name, graphs, n, triples=None, recs=None, cap=None):
    t0 = time.time()
    cnt = 0
    for edges in graphs:
        cnt += 1
        if triples is None:
            tris = [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                    if len({u, v, w}) == 3 and u < w]
        else:
            tris = triples
        for t in tris:
            S.analyse(n, *t, edges, recs)
        if cap and cnt >= cap:
            break
    print(f"{name}: graphs={cnt} recs={len(recs)} time={time.time()-t0:.1f}s", flush=True)


def simple_graphs(n, mlo, mhi):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for m in range(mlo, mhi + 1):
        for combo in itertools.combinations(pairs, m):
            par = list(range(n))
            for p in combo:
                S.union(par, *p)
            if len({S.find(par, x) for x in range(n)}) == 1:
                yield list(combo)


def from_simple(n, pairs, mults):
    e = []
    for p, k in zip(pairs, mults):
        e.extend([p] * k)
    return e


def main():
    random.seed(2462)
    recs = []
    # F1: n=5 simple exhaustive m=4..8
    run_family("F1 n5 simple", simple_graphs(5, 4, 8), 5, recs=recs)
    # F2: n=5 mult<=2 random
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    g2 = []
    for _ in range(400):
        mults = [random.choice([0, 0, 1, 1, 2]) for _ in pairs5]
        e = from_simple(5, pairs5, mults)
        if 4 <= len(e) <= 8:
            g2.append(e)
    run_family("F2 n5 mult", g2, 5, recs=recs)
    # F3: named graphs
    named = {}
    # K_{3,3}
    e = [(i, 3 + j) for i in range(3) for j in range(3)]
    named["K33"] = (6, e)
    # Petersen
    e = [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)] + \
        [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    named["Petersen"] = (10, sorted(tuple(sorted(x)) for x in e))
    # theta(2,2,2) on 0..5: paths 0-1-3, 0-2-4, 0-5-3? build theta between s=0,t=3 with 3 paths
    # s=0, t=3; paths: 0-1-3, 0-2-3, 0-4-5-3  (lengths 2,2,3)
    e = [(0, 1), (1, 3), (0, 2), (2, 3), (0, 4), (4, 5), (5, 3)]
    named["theta223"] = (6, e)
    # K4 with one doubled edge
    e = [(0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    named["K4+2"] = (4, e)
    # C6 + chords (0,3),(1,4)
    e = [(i, (i + 1) % 6) for i in range(6)] + [(0, 3), (1, 4)]
    named["C6+2ch"] = (6, e)
    # dumbbell: two triangles sharing a vertex
    e = [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4), (0, 4)]
    named["dumbbell"] = (5, e)
    # K5
    named["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    for name, (n, e) in named.items():
        if n <= 7:
            tris = [(u, v, w) for u in range(n) for v in range(n) for w in range(n)
                    if len({u, v, w}) == 3 and u < w]
            if n >= 7:
                random.shuffle(tris)
                tris = tris[:40]
            run_family("F3 " + name, [e], n, triples=tris, recs=recs)
    # F4: random multigraphs n=6
    g4 = []
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    for _ in range(120):
        mults = [random.choice([0, 0, 0, 1, 1, 2]) for _ in pairs6]
        e = from_simple(6, pairs6, mults)
        if 5 <= len(e) <= 10:
            g4.append(e)
    run_family("F4 n6 mult", g4, 6, recs=recs)

    bad = [r for r in recs if 2 * (r["A"] - r["B"]) != r["tau"] or r["tau"] < 0]
    cB = [r for r in recs if r["Bstar"] > 0]
    vl = [r for r in recs if r["land"] > 0 or r["badland"] > 0]
    co = [r for r in recs if r["collisions"] > 0]
    bl = [r for r in recs if r["blocked"] > 0]
    summary = dict(records=len(recs), bad_identity=len(bad), with_Bstar=len(cB),
                   Bstar_total=sum(r["Bstar"] for r in recs),
                   valid=sum(r["valid"] for r in recs),
                   blocked=sum(r["blocked"] for r in recs),
                   bad_landing=len(vl), collision_recs=len(co),
                   blocked_recs=len(bl),
                   max_collision=max([r["collisions"] for r in recs], default=0))
    print(json.dumps(summary, indent=2))
    out = dict(summary=summary,
               collision_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m", "collisions")} |
                                  {"witness": r.get("collision_witness")} for r in co[:5]],
               blocked_samples=[{k: r[k] for k in ("n", "u", "v", "w", "m")} |
                                {"ex": r.get("blocked_examples")} for r in bl[:5]],
               bad_landing_samples=vl[:3])
    with open("r2462_suffix_injection_large.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
