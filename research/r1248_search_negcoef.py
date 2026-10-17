"""
R1248(b): search for a negative coefficient / positive root in the compensation
polynomial Delta_ef(t) = Z_{G/e}Z_{G/f} - Z_G Z_{G/ef} at n = 13, 14.
Any negative coefficient would refute "coefficientwise positivity of Delta_ef"
(a sufficient condition for Kahn k=2). Any sign change on t>0 refutes Kahn.
ASCII only. Prints one line per graph (D-69).
"""
import sys, itertools, random, time
sys.path.insert(0, '.')
from research.r1248_threshold_equip import z_poly_dp, R_poly, largest_pos_root, all_edge_pairs

def polyval(p, t):
    s = 0
    for c in reversed(p):
        s = s * t + c
    return s

def check(name, n, edges, maxpairs):
    t1 = time.time()
    pairs = list(all_edge_pairs(n, edges))
    rng = random.Random(hash(name) & 0xffff)
    if len(pairs) > maxpairs:
        pairs = rng.sample(pairs, maxpairs)
    nneg = 0; npos = 0; mn = None
    for (e, f) in pairs:
        R = R_poly(n, edges, e, f)
        if any(c < 0 for c in R):
            nneg += 1
            print("  NEGATIVE COEFFICIENT: %s e=%s f=%s R=%s" % (name, e, f, list(R)), flush=True)
        if largest_pos_root(R) is not None:
            npos += 1
            print("  POSITIVE ROOT: %s e=%s f=%s" % (name, e, f), flush=True)
        v = polyval(R, 1)
        if mn is None or v < mn:
            mn = v
    print("%-10s n=%-3d pairs=%-4d negcoef=%-3d posroot=%-3d minDelta(1)=%s (%.1fs)"
          % (name, n, len(pairs), nneg, npos, mn, time.time() - t1), flush=True)

if __name__ == "__main__":
    t0 = time.time()
    random.seed(20261008)
    # random sparse ER-like at n=13 and n=14
    for n in (13, 14):
        for trial in range(3):
            m = int(round(1.6 * n))
            es = set()
            while len(es) < m:
                a, b = random.sample(range(n), 2)
                es.add((min(a, b), max(a, b)))
            check("ER%d_%d" % (n, trial), n, sorted(es), 6)
    # structured: cycles, ladders, K_{3,3}-like / complete bipartite
    for n in (13, 14):
        check("C%d" % n, n, [(i, (i + 1) % n) for i in range(n)], 8)
    for n in (6, 7):
        check("Lad%d" % n, 2 * n,
              [(i, i + 1) for i in range(n - 1)] + [(n + i, n + i + 1) for i in range(n - 1)]
              + [(i, n + i) for i in range(n)], 8)
    check("K34", 7, [(i, 3 + j) for i in range(3) for j in range(4)], 8)
    check("K44", 8, [(i, 4 + j) for i in range(4) for j in range(4)], 8)
    # hypercube Q3 (n=8), Q4 (n=16 too big) -> Q3
    Q3 = [(v, v ^ (1 << b)) for v in range(8) for b in range(3) if v < (v ^ (1 << b))]
    check("Q3", 8, Q3, 8)
    # Petersen
    Pet = [(0,1),(1,2),(2,3),(3,4),(4,0),(5,7),(7,9),(9,6),(6,8),(8,5),(0,5),(1,6),(2,7),(3,8),(4,9)]
    check("Petersen", 10, Pet, 12)
    print("done in %.1fs" % (time.time() - t0), flush=True)
