# -*- coding: utf-8 -*-
"""R1517c: structured extremal-layer instances (U = 3-forest A0 u spanning tree B0, |E|=2n-4).

For each instance test:
  (1) identity c_SI = c_{T1T2}+c_{PT1}+c_{PT2}   (GAP-60)
  (2) degrees of the single-edge-flip bipartite graph (SI <-> bad3), forward and reverse
  (3) existence of a perfect matching saturating the smaller side
Hypothesis: when c_PP = c_PS = 0 the flip graph is a perfect matching (all degrees 1).
"""
import json, random, importlib.util

spec = importlib.util.spec_from_file_location("mt", "research/r1517b_matching.py")
mt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mt)


def random_tree(n, rng, verts=None):
    verts = list(range(n)) if verts is None else list(verts)
    rng.shuffle(verts)
    edges = []
    for i in range(1, len(verts)):
        j = rng.randrange(i)
        edges.append((verts[i], verts[j]))
    return edges


def random_3forest(n, rng):
    """partition vertices into 3 nonempty blocks (each contains one terminal), trees inside."""
    labels = [1, 2] + [0] * (n - 2)
    rng.shuffle(labels)
    edges = []
    for b in (0, 1, 2):
        verts = [v for v in range(n) if labels[v] == b]
        edges += random_tree(n, rng, verts)
    return edges, labels


def random_tree_avoiding(n, rng, avoid):
    """random spanning tree of K_n avoiding edge set `avoid` (retry)."""
    avoid = set(frozenset(e) for e in avoid)
    for _ in range(200):
        edges = []
        ok = True
        for i in range(1, n):
            cand = [j for j in range(i) if frozenset((i, j)) not in avoid]
            if not cand:
                ok = False
                break
            j = rng.choice(cand)
            edges.append((i, j))
        if ok:
            return edges
    return None


def make_instance(n, rng):
    A, labels = random_3forest(n, rng)
    B = random_tree_avoiding(n, rng, A)
    if B is None:
        return None
    E = A + B
    assert len(E) == 2 * n - 4
    return E


def main():
    rng = random.Random(2026)
    rows = []
    fails_id = 0
    nomatch = 0
    n_inst = 0
    hyp_ok = 0
    hyp_tot = 0
    for n in (7, 8, 9, 10):
        got = 0
        tries = 0
        while got < 12 and tries < 400:
            tries += 1
            E = make_instance(n, rng)
            if E is None:
                continue
            r = mt.analyze_instance(n, E)
            got += 1
            n_inst += 1
            if r["ident"] != 0:
                fails_id += 1
            if r["SI"] and r["matchSI"] != r["SI"]:
                nomatch += 1
            if r["PP"] == 0 and r["PS"] == 0:
                hyp_tot += 1
                fh = r["fwd_deg_hist"]
                bh = r["bwd_deg_hist"]
                if set(fh) <= {1} and set(bh) <= {1} and r["SI"] == r["bad3"]:
                    hyp_ok += 1
            rows.append(r)
            print("n", n, "m", r["m"], "SI", r["SI"], "bad3", r["bad3"], "PP", r["PP"], "PS", r["PS"],
                  "ident", r["ident"], "match", r["matchSI"], "/", r["bad3"],
                  "fwd", r["fwd_deg_hist"], "bwd", r["bwd_deg_hist"], flush=True)
    print("instances", n_inst, "identity-fail", fails_id, "no-perfect-matching", nomatch)
    print("hypothesis (PP=PS=0 => degrees all 1):", hyp_ok, "/", hyp_tot)
    json.dump(rows, open("research/r1517c_structured.json", "w"), indent=1)


if __name__ == "__main__":
    main()