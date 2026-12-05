import sys, itertools
from fractions import Fraction as F

def partitions(k):
    out = []
    def rec(i, blocks):
        if i == k:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out

def canon(p):
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)

def build(m, t):
    PARTS = partitions(m); IDX = {p: i for i, p in enumerate(PARTS)}; N = len(PARTS)
    def Mmat(S):
        Mx = [[F(0)] * N for _ in range(N)]
        for pi, part in enumerate(PARTS):
            for r in range(0, len(S) + 1):
                for T in itertools.combinations(S, r):
                    blocks = [part[k] for k in T]
                    if len(blocks) != len(set(blocks)): continue
                    rep = part[T[0]] if T else None
                    newp = [rep if (T and part[k] == part[T[0]]) else part[k] for k in range(m)]
                    # careful: only blocks of vertices in T get merged
                    newp = list(part)
                    for k in T:
                        newp = [rep if x == part[k] else x for x in newp]
                    Mx[pi][IDX[canon(tuple(newp))]] += F(t) ** r
        return Mx
    def Jmat(a, b):
        # merge blocks of a and b (if distinct), weight 1
        Jx = [[F(0)] * N for _ in range(N)]
        for pi, part in enumerate(PARTS):
            if part[a] == part[b]:
                Jx[pi][pi] += 1
            else:
                newp = [part[a] if x == part[b] else x for x in part]
                Jx[pi][IDX[canon(tuple(newp))]] += 1
        return Jx
    def mul(A, B):
        n = len(A)
        C = [[F(0)] * n for _ in range(n)]
        for i in range(n):
            Ai = A[i]
            for k in range(n):
                a = Ai[k]
                if a == 0: continue
                Bk = B[k]
                for j in range(n):
                    if Bk[j]: C[i][j] += a * Bk[j]
        return C
    def add(A, B, sc=F(1)):
        return [[A[i][j] + sc * B[i][j] for j in range(N)] for i in range(N)]
    return PARTS, IDX, Mmat, Jmat, mul, add

def five_proj(m, PARTS):
    # P[type][state]; types order A,B,Bp,E,D  (m>=3, terminals 0,1,2)
    def typ(part):
        ru, rv, rw = part[0], part[1], part[2]
        if ru != rv and rv != rw and ru != rw: return 0
        if ru == rv: return 4 if rw == ru else 1
        if rv == rw: return 2
        return 3
    P = [[0] * len(PARTS) for _ in range(5)]
    for pi, part in enumerate(PARTS):
        P[typ(part)][pi] += 1
    return P

def apply(P, v):
    return [sum(P[k][i] * v[i] for i in range(len(v))) for k in range(5)]

def Bil(u, v):
    A, B, Bp, E, D = u
    a, b, bp, e, d = v
    return (B * bp + b * Bp) + (B * e + b * E + Bp * e + bp * E + 2 * E * e) + (A * e + a * E) - (A * d + a * D)

if __name__ == '__main__':
    m = int(sys.argv[1])
    t = F(int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else F(1, 3)
    PARTS, IDX, Mmat, Jmat, mul, add = build(m, t)
    N = len(PARTS)
    P = five_proj(m, PARTS)
    A = list(range(m))
    MA = Mmat(A)
    lam = 1 + m * t
    NA = [[MA[i][j] - (lam if i == j else 0) for j in range(N)] for i in range(N)]
    eA = [F(0)] * N; eA[IDX[tuple(range(m))]] = F(1)
    def vmul(v, Mx):
        return [sum(v[i] * Mx[i][j] for i in range(N)) for j in range(N)]
    def vmulN(v):
        return [sum(v[i] * NA[i][j] for i in range(N)) for j in range(N)]
    us = [eA]
    if True:
        for _ in range(m - 1):
            us.append(vmulN(us[-1]))
    for x in range(m):
        Fx = [[F(1) if i == j else F(0) for j in range(N)] for i in range(N)]
        for s in range(m):
            if s == x: continue
            Iplus = add([[F(1) if i == j else F(0) for j in range(N)] for i in range(N)], Jmat(x, s), t)
            Fx = mul(img := Fx, Iplus)
        w0 = vmul(eA, Fx)
        ws = [w0]
        for _ in range(m - 1):
            ws.append(vmulN(ws[-1]))
        print('m', m, 't', t, 'x', x)
        for i in range(m):
            for j in range(m):
                val = Bil(apply(P, us[i]), apply(P, ws[j]))
                if val != 0:
                    print('  B[%d,%d] = %s   (i+j=%d)' % (i, j, val, i + j), flush=True)
        # key check: vanish for i+j <= 2m-5 ?
        bad = [(i, j) for i in range(m) for j in range(m) if i + j <= 2 * m - 5 and Bil(apply(P, us[i]), apply(P, ws[j])) != 0]
        print('  nonvanishing with i+j<=2m-5:', bad, flush=True)
