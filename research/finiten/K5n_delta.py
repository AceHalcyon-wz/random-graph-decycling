import sympy as sp

t, n = sp.symbols('t n', positive=True)
m = 5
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
print('states', len(PARTS))

def canon(p):
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)

Mrows = [[] for _ in PARTS]
for pi, part in enumerate(PARTS):
    acc = {}
    for Tmask in range(1 << m):
        T = [k for k in range(m) if (Tmask >> k) & 1]
        blocks = [part[k] for k in T]
        if len(blocks) != len(set(blocks)):
            continue
        rep = part[T[0]] if T else None
        newp = list(part)
        for k in T:
            newp = [rep if x == part[k] else x for x in newp]
        q = IDX[canon(tuple(newp))]
        acc[q] = acc.get(q, 0) + t**len(T)
    Mrows[pi] = acc

def vmul(v):
    """row vector v times M"""
    out = [sp.Integer(0)] * len(PARTS)
    for i, coef in enumerate(v):
        if coef == 0:
            continue
        for j, w in Mrows[i].items():
            out[j] = sp.expand(out[j] + coef * w)
    return out

def vmulN(v):
    """row vector times N = M - lam I"""
    w = vmul(v)
    return [sp.expand(w[j] - lam * v[j]) for j in range(len(PARTS))]

v = [sp.Integer(0)] * len(PARTS)
v[IDX[tuple(range(m))]] = sp.Integer(1)  # all separate
vs = [v]
for j in range(1, m):
    vs.append(vmulN(vs[-1]))
# check N^m = 0
print('N^m zero?', all(x == 0 for x in vmulN(vs[-1])))

c = []
for st in range(len(PARTS)):
    expr = sp.Integer(0)
    for j in range(m):
        expr += sp.binomial(n, j) * vs[j][st] / lam**j
    c.append(sp.expand(lam**n * expr))

def canon3(p):
    return canon(p[:3])
res = {}
for pi, part in enumerate(PARTS):
    r = canon3(part)
    res[r] = sp.expand(res.get(r, sp.Integer(0)) + c[pi])
A_ = res.get((0,1,2), sp.Integer(0)); B_ = res.get((0,0,1), sp.Integer(0))
Bp = res.get((0,1,1), sp.Integer(0)); E_ = res.get((0,1,0), sp.Integer(0))
D_ = res.get((0,0,0), sp.Integer(0))
Delta = sp.expand(B_*Bp + B_*E_ + Bp*E_ + E_**2 + A_*E_ - A_*D_)
print('Delta(K5n) =', sp.factor(sp.simplify(Delta)))
