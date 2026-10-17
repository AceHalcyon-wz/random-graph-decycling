"""
R1206-D: domain test on SPARSE 2-CONNECTED graphs.

The gluing reduction (R1206-A) says the compensation inequality only has to be
proved for 2-connected H.  All earlier scans were small/dense (atlas n<=7,
sandwich graphs n<=12); here we test the domain that the reduction actually
points at: sparse 2-connected graphs with long paths (cycle + chords, and
theta-graphs with long legs), random terminal placements, coefficientwise.

Reuses the DFS+rollback enumerator from na_compensation_allterm2.

Usage: python research/na_compensation_sparse2c.py [nrep] [budget_seconds]
"""
import sys, itertools, random, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'research'))
from na_compensation_allterm2 import scan, Nmin   # DFS+rollback enumerator


def cycle_plus_chords(n, k, rng):
    order = list(range(n))
    rng.shuffle(order)
    edges = [(order[i], order[(i + 1) % n]) for i in range(n)]
    have = {frozenset(e) for e in edges}
    tries = 0
    while k > 0 and tries < 50:
        tries += 1
        i, j = rng.sample(range(n), 2)
        if abs(i - j) in (1, n - 1):
            continue
        e = frozenset((i, j))
        if e in have:
            continue
        have.add(e)
        edges.append((i, j))
        k -= 1
    return edges


def theta(legs, rng):
    """three internally disjoint paths between 0 and 1."""
    edges, nxt = [], 2
    for L in legs:
        prev = 0
        for _ in range(L - 1):
            edges.append((prev, nxt))
            prev = nxt
            nxt += 1
        edges.append((prev, 1))
    return nxt, edges


def main():
    nrep = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
    rng = random.Random(20260919)
    t0 = time.time()
    tested = fails = gates = 0
    tight = []
    kn = 0
    for rep in range(nrep):
        if time.time() - t0 > budget:
            print('BUDGET at rep %d' % rep, flush=True)
            break
        cases = []
        for n in (8, 10, 12, 14):
            for k in (0, 1, 2):
                cases.append((n, cycle_plus_chords(n, k, rng)))
        for legs in [(4, 4, 4), (5, 5, 5), (6, 6, 6), (3, 5, 7), (7, 7, 7), (2, 8, 8)]:
            n, e = theta(legs, rng)
            if n <= 15:
                cases.append((n, e))
        for n, edges in cases:
            subs = list(itertools.combinations(range(n), 4))
            rng.shuffle(subs)
            for terms in subs[:6]:
                cnt = scan(n, edges, terms)
                mn, N, g = Nmin(n, cnt)
                tested += 1
                kn += 1
                if not g:
                    gates += 1
                    print('GATE', n, sorted(edges)[:4], terms, flush=True)
                if mn < 0:
                    fails += 1
                    print('FAIL n=%d m=%d terms=%s min=%d' % (n, len(edges), terms, mn),
                          flush=True)
                if mn <= 0:
                    tight.append((mn, n, len(edges), terms))
        print('rep %d tested=%d fails=%d elapsed=%.0fs'
              % (rep, tested, fails, time.time() - t0), flush=True)
    print('TOTAL tested=%d fails=%d gates=%d elapsed=%.0fs'
          % (tested, fails, gates, time.time() - t0), flush=True)
    tight.sort()
    for w in tight[:8]:
        print('tight', w, flush=True)


if __name__ == '__main__':
    main()
