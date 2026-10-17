"""
R1263b. Adversarial test of the corrected one-edge statement   X(N,e) <= 0
(equivalently: p0 >= p1, i.e. odds(e in F | a NOT~ b) <= odds(e in F | a ~ b),
i.e. "e in F" is POSITIVELY associated with "a ~ b" for the weighted forest
measure).  Covered here: bridges, cut vertices, disconnected networks, loops,
very small / very large weights, and both SP and non-SP graphs.
ASCII only (D-79).
"""
import sys
from fractions import Fraction
import random, itertools
sys.path.insert(0, '.')
from research.r1262_cross_factor import one_edge_data


def Xval(n, edges, wlist, a, b, ie):
    A0, A1, B0, B1 = one_edge_data(n, edges, wlist, a, b, ie)
    return A1 * B0 - A0 * B1


def run(name, n, edges, a, b, W, acc):
    for ie in range(len(edges)):
        x = Xval(n, edges, W, a, b, ie)
        acc[0] += 1
        if x > 0:
            acc[1] += 1
            print("   X>0 !! %s e=%s X=%s edges=%s" % (name, edges[ie], x, edges),
                  flush=True)
        elif x == 0:
            acc[2] += 1


def main():
    rng = random.Random(20261021)
    acc = [0, 0, 0]
    # structured: path (e may be a bridge), star, cycle, ladders, theta, K23
    structs = [
        ("path4", 4, [(0, 1), (1, 2), (2, 3)], 0, 3),
        ("star3", 4, [(0, 1), (0, 2), (0, 3)], 1, 2),
        ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], 0, 2),
        ("C6", 6, [(i, (i + 1) % 6) for i in range(6)], 0, 3),
        ("L3", 6, [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)], 1, 4),
        ("L4", 8, [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7),
                   (0, 4), (1, 5), (2, 6), (3, 7)], 1, 5),
        ("theta222", 5, [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1)], 0, 1),
        ("K23", 5, [(i, 2 + j) for i in range(2) for j in range(3)], 0, 1),
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)], 0, 1),
        ("K5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)], 0, 1),
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)], 0, 3),
        # disconnected: terminals in different components
        ("disc", 4, [(0, 1), (2, 3)], 0, 2),
        # with a pendant (cut vertex)
        ("pend", 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)], 1, 3),
    ]
    weight_sets = {
        "uniform1": lambda m: [Fraction(1)] * m,
        "small": lambda m: [Fraction(1, 100)] * m,
        "large": lambda m: [Fraction(100)] * m,
        "geom2": lambda m: [Fraction(2) ** (i % 5) for i in range(m)],
        "geomhalf": lambda m: [Fraction(1, 2) ** (i % 5) for i in range(m)],
    }
    for (name, n, edges, a, b) in structs:
        for wn, wf in weight_sets.items():
            run("%s/%s" % (name, wn), n, edges, a, b, wf(len(edges)), acc)
        for _ in range(6):
            W = [Fraction(rng.randint(1, 50), rng.randint(1, 50)) for _ in edges]
            run("%s/rand" % name, n, edges, a, b, W, acc)
    print("ADVERSARIAL: cases=%d  X>0 (falsifies X<=0): %d  X=0: %d"
          % (acc[0], acc[1], acc[2]), flush=True)


if __name__ == "__main__":
    main()
