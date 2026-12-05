import numpy as np, sys
sys.path.insert(0, 'research/finiten')
from type_engine import five_types

def pad(p, L):
    return np.pad(p, (0, L - len(p)))

def delta_direct(nn):
    H = [(a, b) for a in (0, 1, 2, 3) for b in range(4, 4 + nn)]
    types = five_types(4 + nn, H, 0, 1, 2)
    L = max(len(x) for x in types)
    A, B, Bp, E, D = [pad(x, L) for x in types]
    return np.convolve(B + E, Bp + E) - np.convolve(A, D - E)

def pred(nn):
    if nn < 2:
        return None
    s = np.array([1, 4], dtype=np.int64)
    p = np.array([1], dtype=np.int64)
    for _ in range(2 * nn - 4):
        p = np.convolve(p, s)
    br = np.array([1, 12, 46, 56, 19 * nn * nn + 110 * nn, 72 * nn * nn, 16 * nn ** 3], dtype=np.int64)
    return np.convolve(np.convolve(np.array([0, 0, nn], dtype=np.int64), p), br)

for nn in [1, 2, 3]:
    d = delta_direct(nn)
    pr = pred(nn)
    if pr is None:
        print('n', nn, 'direct', list(map(int, d)))
        continue
    L = max(len(d), len(pr))
    print('n', nn, 'match', np.array_equal(pad(d, L), pad(pr, L)))
    if not np.array_equal(pad(d, L), pad(pr, L)):
        print('  direct', list(map(int, d)))
        print('  pred  ', list(map(int, pr)))
