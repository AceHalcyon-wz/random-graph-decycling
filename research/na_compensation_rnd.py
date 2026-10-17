"""R1191 -- random graphs n = 8..14 (m <= 13): exact coefficient decider."""
import random
import sys

import networkx as nx

from na_compensation_fast import hist_of, decide

random.seed(2026)


def main():
    ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    rng = random.Random(99)
    neg = 0
    tot = 0
    worst = None
    for _ in range(ntr):
        n = rng.randint(8, 14)
        p = rng.uniform(0.25, 0.8)
        G = nx.gnp_random_graph(n, p, seed=rng.randrange(10 ** 9))
        E = sorted(G.edges())
        if not E or len(E) > 13:
            continue
        if rng.random() < 0.3:                    # multigraph flavour
            E = E + [rng.choice(E)]
        if len(E) > 13:
            continue
        hist, pidx, m = hist_of(n, E)
        for _ in range(6):
            terms = tuple(rng.randrange(n) for _ in range(4))
            tot += 1
            mn, cs = decide(n, E, hist, pidx, m, terms)
            if mn < 0:
                neg += 1
                print('NEG n=%d E=%s terms=%s coeffs=%s' % (n, E, terms, cs))
            if worst is None or mn < worst[0]:
                worst = (mn, n, E, terms)
    print('random configs=%d  negative=%d' % (tot, neg))
    print('worst min coefficient %d (n=%d)' % (worst[0], worst[1]))


if __name__ == '__main__':
    main()
