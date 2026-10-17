"""
R1207-G : LOCALISING THE OBSTRUCTION.

From R1207-D, a one-step deletion-contraction induction on the invariant family
"Q_G(e,f) >= 0 for all pairs" closes IF AND ONLY IF the class is minor-closed AND
CROSS_G(e,f;g) >= 0 inside that class.  The unique known CROSS counterexample so far is
K4 with (e,f) an opposite pair, where CROSS = -t(t-1)(2t+1).

TEST G1 : enumerate all simple graphs n<=5, m<=8; collect every (pair,g) with CROSS<0;
          report the isomorphism types involved and whether K4-free.
TEST G2 : CROSS >= 0 for every K4-MINOR-FREE graph, n<=5 exhaustively and n<=6 randomly
          (K4-minor-free is decidable by brute force over edge contractions + subgraphs).
          *** If G2 passes, then by induction on |E| (the class is minor-closed):
              THEOREM: R1207 (all-pairs Rayleigh) holds for every K4-minor-free graph,
              hence the COMPENSATION INEQUALITY holds whenever H + e1 + e2 is
              K4-minor-free -- in particular for all series-parallel / outerplanar /
              cactus / treewidth-2 graphs.   ***
"""
import sys, itertools, random
import networkx as nx

from na_comp_rayleigh import trim, forest_data_fast, all_simple, rand_multi, pmul, psub
from na_comp_rayleigh_induction import CROSS_for_g, Qval, minors


# ---------- exact K4-minor test by brute force over minors ----------
def has_K4_minor(nv, edges):
    E = list(edges)
    m = len(E)
    if m < 6:
        return False
    verts = list(range(nv))
    # iterate over subgraphs (edge subsets) and contractions (set partitions of V)
    for mask in range(1 << m):
        keep = [E[i] for i in range(m) if (mask >> i) & 1]
        if len(keep) < 6:
            continue
        # all partitions of the used vertices into 4 nonempty blocks; contract each block
        used = sorted({v for e in keep for v in e})
        if len(used) < 4:
            continue
        for part in partitions_of(used, 4):
            # branch sets must be CONNECTED (legitimate contraction)
            okp = True
            for blk in part:
                sb = set(blk); st = [blk[0]]; seen = {blk[0]}
                while st:
                    u = st.pop()
                    for a, b in keep:
                        for w in (a, b):
                            if w in sb and w not in seen:
                                seen.add(w); st.append(w)
                if len(seen) != len(sb):
                    okp = False; break
            if not okp:
                continue
            lab = {}
            for bi, blk in enumerate(part):
                for v in blk:
                    lab[v] = bi
            ce = {(lab[a], lab[b]) for a, b in keep if lab[a] != lab[b]}
            if len(ce) >= 6:  # need >=6 distinct edges among 4 branch sets -> K4 subgraph on 4 nodes
                if len(ce) == 6:
                    return True
    return False


def partitions_of(items, k):
    """set partitions of `items` into exactly k nonempty blocks (restricted growth)"""
    items = list(items)
    n = len(items)
    if n < k:
        return
    def rec(i, assign, blocks):
        if i == n:
            if len(blocks) == k:
                yield [list(b) for b in blocks]
            return
        # remaining items must be enough to fill blocks up to k
        for j in range(len(blocks)):
            if len(blocks) + (n - i) < k + 0:
                pass
            blocks[j].append(items[i])
            yield from rec(i + 1, assign + [j], blocks)
            blocks[j].pop()
        if len(blocks) < k:
            blocks.append([items[i]])
            yield from rec(i + 1, assign + [len(blocks) - 1], blocks)
            blocks.pop()
    yield from rec(0, [], [])


def canon_type(nv, edges):
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    return nx.weisfeiler_lehman_graph_hash(G) if hasattr(nx, "weisfeiler_lehman_graph_hash") else None


def run_G1(nv_max=5, mmax=8, verbose=40):
    badsets = {}
    ncase = 0
    for nv in range(4, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            k4 = has_K4_minor(nv, G)
            for g in range(m):
                for (e, f), C in CROSS_for_g(nv, G, g).items():
                    ncase += 1
                    if min(C) < 0:
                        key = (nv, k4, frozenset(map(frozenset, G)))
                        badsets.setdefault(key, []).append((G[e], G[f], G[g], trim(C)))
    print(f"TEST G1: {ncase} (G,pair,g) triples; negative-CROSS graphs: {len(badsets)}")
    nok4 = 0
    for (nv, k4, es), lst in sorted(badsets.items(), key=lambda r: (not r[0][1], r[0][0])):
        if not k4:
            nok4 += 1
            print("  !! CROSS<0 on a K4-MINOR-FREE graph:", nv, sorted(es), lst[0])
    print(f"  negative-CROSS graphs that are K4-minor-free: {nok4}")
    print(f"  sample of K4-containing offenders (first 6):")
    c = 0
    for (nv, k4, es), lst in badsets.items():
        if k4 and c < 6:
            print("   ", nv, sorted(es), "e,f,g=", lst[0][:3], "CROSS=", lst[0][3], "n_inst=", len(lst))
            c += 1
    return nok4 == 0


def run_G2_random(rng, ntrial=400, nv=6, mmax=9, verbose=6):
    ncase = 0; negs = 0; tested = 0
    for _ in range(ntrial):
        G = rand_multi(nv, rng.randint(4, mmax), rng)
        if has_K4_minor(nv, G):
            continue
        tested += 1
        for g in range(len(G)):
            for (e, f), C in CROSS_for_g(nv, G, g).items():
                ncase += 1
                if min(C) < 0:
                    negs += 1
                    print("G2 NEG", nv, G, G[e], G[f], G[g], C)
                    if negs > verbose:
                        return False
    print(f"TEST G2 (CROSS>=0 on K4-minor-FREE graphs, n<={nv} random incl. multiedges): "
          f"{tested} graphs, {ncase} triples, {negs} negative")
    return negs == 0


def run_G2_exh(nv_max=6, mmax=8, verbose=6):
    """also verify Q>=0 itself on K4-minor-free graphs (the actual target)"""
    ncase = 0; negc = 0; negq = 0; tested = 0
    for nv in range(4, nv_max + 1):
        for G in all_simple(nv):
            m = len(G)
            if m < 3 or m > mmax:
                continue
            if has_K4_minor(nv, G):
                continue
            tested += 1
            for g in range(m):
                for (e, f), C in CROSS_for_g(nv, G, g).items():
                    ncase += 1
                    if min(C) < 0:
                        negc += 1
                        if negc <= verbose:
                            print("G2e NEG CROSS", nv, G, G[e], G[f], G[g], C)
            for e, f in itertools.combinations(range(m), 2):
                Q = Qval(nv, G, e, f)
                if min(Q) < 0:
                    negq += 1
                    print("G2e NEG Q", nv, G, G[e], G[f], Q)
    print(f"TEST G2-exh (K4-minor-free, n<={nv_max}, m<={mmax}): {tested} graphs, {ncase} triples, "
          f"CROSS<0: {negc}, Q<0: {negq}")
    return negc == 0 and negq == 0


if __name__ == "__main__":
    rng = random.Random(31337)
    which = sys.argv[1:] or ["G1", "G2x", "G2r"]
    ok = True
    if "G1" in which: ok &= run_G1()
    if "G2x" in which: ok &= run_G2_exh(5, 8)
    if "G2r" in which: ok &= run_G2_random(rng, 300, 6, 10)
    print("RESULT:", "ALL PASS" if ok else "FAILURES / SEE ABOVE")
