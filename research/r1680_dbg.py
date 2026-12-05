r"""r1680_dbg.py : exact-integer check of the union-profile identity for j=5 on one d=4,n=15 graph."""
import sys, itertools, importlib.util, os, json, math
from fractions import Fraction
HERE = r'D:/Users/15272/Desktop/AI4MATH/research'
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
sys.stdout.reconfigure(encoding='utf-8')
d, n, k, seed, idx = 4, 15, 10, 991415, int(sys.argv[1]) if len(sys.argv) > 1 else 0
rng = sw.Rng(seed)
for gi in range(idx + 1):
    adj, Elist = sw.build_regular(n, d, rng)
E = [(min(u, v), max(u, v)) for (u, v) in Elist]
m = len(E)
# exact E[(e)_5] as a rational number: sum over k-subsets of (e)_5 / C(n,k)
num = 0
for comb in itertools.combinations(range(n), k):
    S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
    q = 1
    for t in range(5):
        q *= (e - t)
    num += q
den = math.comb(n, k)
exact = Fraction(num, den)
# exact prediction 120 * sum_u (k)_u/(n)_u * U_u
vmask = [(1 << u) | (1 << v) for (u, v) in E]
U = [0] * 11
for comb in itertools.combinations(range(m), 5):
    z = 0
    for t in comb:
        z |= vmask[t]
    U[z.bit_count()] += 1
pred = Fraction(0)
for u in range(5, 11):
    cu = Fraction(math.prod(k - t for t in range(u)), math.prod(n - t for t in range(u)))
    pred += cu * U[u]
pred *= 120
print('graph', idx, 'U5..U10', U[5:11])
print('exact  E[(e)_5] =', float(exact))
print('predicted       =', float(pred))
print('exact rational difference =', exact - pred, ' rel =', float((pred - exact) / exact))
