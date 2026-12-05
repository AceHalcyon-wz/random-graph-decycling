"""R2034b: disjoint-pair behaviour of Delta (K4 etc.) and evaluation-form tests."""
import sys, random, itertools
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import delta_multivar, forests_masks, poly_of_forests, pmul_dict, psub_dict
from factor_2034 import poly_after

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
W4 = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]


def ev(D, vals):
    s = 0.0
    for k, c in D.items():
        t = float(c)
        for i, a in enumerate(k):
            t *= vals[i] ** a
        s += t
    return s


def report(name, n, E, ie, jf, nsamp=200):
    D = delta_multivar(n, E, ie, jf)
    neg = {k: v for k, v in D.items() if v < 0}
    m = len(E) - 2
    rng = random.Random(7)
    mn = 1e99
    for _ in range(nsamp):
        vals = [10 ** rng.uniform(-2, 2) for _ in range(m)]
        v = ev(D, vals)
        mn = min(mn, v)
    print('%s pair(%d,%d) monomials=%d negcoeff=%d  min_eval_over_rand=%8.3f' %
          (name, ie, jf, len(D), len(neg), mn))
    if neg:
        print('   sample neg:', sorted(neg.items(), key=lambda kv: kv[1])[:3])


print('--- disjoint pairs ---')
report('K4', 4, K4, 0, 5)      # (0,1),(2,3) disjoint
report('K4', 4, K4, 1, 4)      # (0,2),(1,3) disjoint
report('C4', 4, C4, 0, 2)      # (0,1),(2,3) disjoint
report('K33', 6, K33, 0, 7)    # (0,3),(1,4)? 0=(0,3),7=(1,4): disjoint
print('--- adjacent controls ---')
report('K4', 4, K4, 0, 1)
report('C4', 4, C4, 0, 1)
print('--- random graphs, all pairs: eval test (is Delta>=0 on positive orthant even for disjoint?) ---')
rng = random.Random(11)
bad_eval = 0
bad_adj_eval = 0
tot = 0
for trial in range(30):
    n = rng.randint(4, 7)
    allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
    rng.shuffle(allE)
    m = min(len(allE), n + rng.randint(0, 4))
    E = allE[:m]
    pairs = list(itertools.combinations(range(m), 2))
    rng.shuffle(pairs)
    for (ie, jf) in pairs[:3]:
        a, b = E[ie]
        c, d = E[jf]
        shared = len({a, b} & {c, d})
        if shared == 2:
            continue
        D = delta_multivar(n, E, ie, jf)
        vals_set = [[10 ** rng.uniform(-3, 3) for _ in range(m - 2)] for _ in range(40)]
        vals_set.append([1.0] * (m - 2))
        mn = min(ev(D, v) for v in vals_set)
        tot += 1
        if mn < -1e-9:
            if shared == 1:
                bad_adj_eval += 1
                print('ADJ EVAL NEG', n, E, ie, jf, mn)
            else:
                bad_eval += 1
                print('DISJOINT EVAL NEG', n, E, ie, jf, mn)
print('pairs tested', tot, 'adjacent eval-neg', bad_adj_eval, 'disjoint eval-neg', bad_eval)
