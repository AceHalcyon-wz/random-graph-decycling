import sympy as sp
import sys

m = int(sys.argv[1]) if len(sys.argv) > 1 else 4
t, n = sp.symbols('t n', positive=True)
lam = 1 + m*t

def partitions(k):
    out = []
    def rec(i, blocks):
        if i == k:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out
PARTS = partitions(m)
IDX = {p: i for i, p in enumerate(PARTS)}
NST = len(PARTS)
print('m', m, 'states', NST, flush=True)

def canon(p):
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)

Mrows = []
for pi, part in enumerate(PARTS):
    acc = {}
    for Tmask in range(1 << m):
        T = [k for k in range(m) if (Tmask >> k) & 1]
        blocks = [part[k] for k in T]
        if len(blocks) != len(set(blocks)): continue
        rep = part[T[0]] if T else None
        newp = list(part)
        for k in T:
            newp = [rep if x == part[k] else x for x in newp]
        q = IDX[canon(tuple(newp))]
        acc[q] = acc.get(q, 0) + t**len(T)
    Mrows.append(acc)

def vmulM(v):
    out = [sp.Integer(0)] * NST
    for i, c in enumerate(v):
        if c == 0: continue
        for j, w in Mrows[i].items():
            out[j] = sp.expand(out[j] + c * w)
    return out

def vmulN(v):
    w = vmulM(v)
    return [sp.expand(w[j] - lam * v[j]) for j in range(NST)]

def fixed_step(v, a, b):
    out = [sp.expand(x) for x in v]
    for pi, part in enumerate(PARTS):
        if part[a] == part[b]: continue
        q = canon(tuple(part[i] if part[i] != part[b] else part[a] for i in range(m)))
        out[IDX[q]] = sp.expand(out[IDX[q]] + t * v[pi])
    return out

def expand_block(v0, k):
    """v0 * M^k = lam^k sum_j C(k,j) (v0 N^j)/lam^j"""
    vs = [v0]
    for j in range(1, m):
        vs.append(vmulN(vs[-1]))
    out = []
    for st in range(NST):
        e = sp.Integer(0)
        for j in range(m):
            e += sp.binomial(k, j) * vs[j][st] / lam**j
        out.append(sp.expand(lam**k * e))
    return out

def project5(vec):
    res = {}
    for pi, part in enumerate(PARTS):
        r = canon(part[:3])
        res[r] = sp.expand(res.get(r, sp.Integer(0)) + vec[pi])
    return [res.get(k, sp.Integer(0)) for k in [(0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)]]

def Q(v):
    A_, B_, Bp, E_, D_ = v
    return sp.expand(B_*Bp + B_*E_ + Bp*E_ + E_**2 + A_*E_ - A_*D_)

def polar(u, v):
    return sp.expand((Q([sp.expand(u[i]+v[i]) for i in range(5)]) - Q(u) - Q(v)) / 2)

eA = [sp.Integer(0)] * NST
eA[IDX[tuple(range(m))]] = sp.Integer(1)

cH = expand_block(eA, n)
vH = project5(cH)

for x in range(m):
    v0 = eA[:]
    for s in range(m):
        if s != x:
            v0 = fixed_step(v0, x, s)
    cG = expand_block(v0, n - 1)
    vG = project5(cG)
    Phi = sp.simplify(2 * polar(vH, vG))
    print('x =', x, 'Phi =', sp.factor(Phi), flush=True)
