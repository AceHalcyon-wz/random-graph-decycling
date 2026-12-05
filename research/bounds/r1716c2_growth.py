"""R1716-C2: growth of the negativity threshold t_n := max{ positive real zeros of Q^c }
over all configurations with n vertices.  Randomised maximisation with hill climbing.

If t_n grows like n (or faster), the ear route to Kahn is dead at t = e^{beta*} ~ 1e5..1e19.
If t_n stays bounded (or grows like log n), the route survives for large n.
"""

import itertools
import sys

import numpy as np

from r1716c_threshold_scaling import analyse, forest_masks, maxposroot


def random_graph(n, rng):
    hi = min(int(1.5 * n) + 1, 12)
    if hi <= n + 1:
        hi = n + 2
    m = int(rng.integers(n, hi))
    e = [tuple(sorted(rng.choice(n, 2, replace=False).tolist())) for _ in range(m)]
    return list(dict.fromkeys(e))


def best_for_graph(n, e0, rng, npairs=3, nq=6):
    S = set(e0)
    cand = [(a, b) for a in range(n) for b in range(a + 1, n) if (a, b) not in S]
    if not cand or len(e0) < 2:
        return 0.0, None
    masks = forest_masks(n, e0)
    best = 0.0
    arg = None
    for _ in range(min(npairs, len(cand))):
        p, q = cand[int(rng.integers(len(cand)))]
        pairs = list(itertools.combinations(range(len(e0)), 2))
        if len(pairs) > nq:
            idx = rng.choice(len(pairs), nq, replace=False)
            pairs = [pairs[i] for i in idx]
        for (i, j) in pairs:
            Q0, Qc, C, QG = analyse(n, e0, p, q, i, j, masks)
            mr = maxposroot(Qc)
            if mr > best:
                best = mr
                arg = (tuple(e0), (p, q), (e0[i], e0[j]), tuple(Qc))
    return best, arg


def main():
    rng = np.random.default_rng(20261027)
    print("R1716-C2:  t_n = max positive real zero of Q^c, randomised maximisation")
    print("   n    trials   best_root      polynomial witness")
    prev = {}
    for n in range(5, 15):
        best = 0.0
        arg = None
        trials = 260 if n <= 9 else 160
        for _ in range(trials):
            e0 = random_graph(n, rng)
            r, a = best_for_graph(n, e0, rng)
            if r > best:
                best, arg = r, a
        print("  %2d   %6d   %10.5f    %s"
              % (n, trials, best, (arg[3][:min(len(arg[3]), 16)] if arg else "")))
        sys.stdout.flush()
        prev[n] = best
    ns = sorted(prev)
    print("summary: n -> t_n :", ", ".join("%d:%.3f" % (n, prev[n]) for n in ns))


if __name__ == "__main__":
    main()
