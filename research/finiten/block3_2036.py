"""R2036: three-vertex connection inequality -- block reduction gate, tightness census,
and an independent coefficientwise gate of the new form on random H (all triples)."""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict
from conn_2035 import conn_sums

def delta3(n, E, labels, slot, nv, u, v, w):
    triples = [(u, v), (v, w), (u, w), (u, v, w)]
    Z, RS = conn_sums(n, E, labels, slot, nv, triples)
    A = pmul_dict(RS[(u, v)], RS[(v, w)])
    B = pmul_dict(Z, RS[(u, w)])
    C = pmul_dict(Z, RS[(u, v, w)])
    out = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            out[k] = val
    return out, Z

def prep(n, E):
    labels = list(range(len(E)))
    slot = {i: i for i in range(len(E))}
    return labels, slot, len(E)

# ---------- A. 1-sum (block) factorization ----------
def block_gate():
    # bowtie: triangles (0,1,2) and (2,3,4) sharing vertex 2
    E = [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (2, 4)]
    n = 5
    labels, slot, nv = prep(n, E)
    D, _ = delta3(n, E, labels, slot, nv, 0, 1, 2)
    # triangle 1 alone, variables 0,1,2 mapped to slots 0,1,2
    E1 = [(0, 1), (1, 2), (0, 2)]
    l1, s1, n1 = prep(3, E1)
    D1, Z1 = delta3(3, E1, l1, s1, n1, 0, 1, 2)
    # Z of triangle 2 (edges 3,4,5)
    E2 = [(2, 3), (3, 4), (2, 4)]
    l2 = list(range(3))
    s2 = {i: 3 + i for i in range(3)}
    Z2p, _ = conn_sums(5, E2, l2, s2, 6, [])
    Z2sq = pmul_dict(Z2p, Z2p)
    rhs = pmul_dict(D1, Z2sq)
    print('block gate: equal =', D == rhs, '(monomials %d)' % len(D), flush=True)

# ---------- B. tightness census ----------
def tight_census(name, n, E, tp):
    labels, slot, nv = prep(n, E)
    D, Z = delta3(n, E, labels, slot, nv, *tp)
    zeros = [k for k in D if D[k] == 0]
    # monomials of the whole ring that are achievable: from Z (all forests with multiplicities)
    maxexp = [0] * nv
    for k in Z:
        for i, a in enumerate(k):
            maxexp[i] = max(maxexp[i], a)
    cand = []
    for k in itertools.product(*[range(mx + 1) for mx in maxexp]):
        cand.append(k)
    zero_cnt = sum(1 for k in cand if D.get(k, 0) == 0)
    simple = sum(1 for k in cand if max(k) <= 1)
    print('%-6s tp=%s #monomials=%d #zero-coeff=%d/%d  #simple-monomials=%d' %
          (name, tp, len(D), zero_cnt, len(cand), simple), flush=True)

# ---------- C. broad coefficientwise gate ----------
def broad_gate(trials=10, seed=99):
    rng = random.Random(seed)
    bad = 0
    tot = 0
    for t in range(trials):
        n = rng.randint(4, 7)
        allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
        rng.shuffle(allE)
        m = min(len(allE), n + rng.randint(0, 2))
        E = allE[:m]
        labels, slot, nv = prep(n, E)
        for tp in itertools.combinations(range(n), 3):
            D, _ = delta3(n, E, labels, slot, nv, *tp)
            tot += 1
            if any(v < 0 for v in D.values()):
                bad += 1
                print('NEG', n, E, tp, min(D.values()), flush=True)
    print('broad gate: triples %d, negative %d' % (tot, bad), flush=True)

if __name__ == '__main__':
    block_gate()
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4)]
    tight_census('K4', 4, K4, (0, 1, 2))
    tight_census('C4', 4, C4, (0, 1, 2))
    tight_census('W4', 5, W4, (0, 1, 4))
    broad_gate()
