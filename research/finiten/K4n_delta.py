import sympy as sp
import itertools, json

t, n = sp.symbols('t n', positive=True)
lam = 1 + 4*t

def partitions(k):
    out = []
    def rec(i, blocks):
        if i == k:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out
PARTS = partitions(4)
IDX = {p: i for i, p in enumerate(PARTS)}
def canon(p):
    m = {}; out = []
    for x in p:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)
S_all = (0, 1, 2, 3)
M = sp.zeros(15, 15)
for pi, part in enumerate(PARTS):
    for Tmask in range(16):
        T = [k for k in range(4) if (Tmask >> k) & 1]
        blocks = [part[k] for k in T]
        if len(blocks) != len(set(blocks)):
            continue
        rep = part[T[0]] if T else None
        newp = list(part)
        for k in T:
            newp = [rep if x == part[k] else x for x in newp]
        q = canon(tuple(newp))
        M[pi, IDX[q]] += t**len(T)

I = sp.eye(15)
N = sp.expand(M - lam*I)
N2 = sp.expand(N*N)
N3 = sp.expand(N2*N)
print('N^4 zero?', sp.simplify(N3*N) == sp.zeros(15,15))

# row vector e_A
eA = [sp.Integer(0)]*15; eA[IDX[(0,1,2,3)]] = sp.Integer(1)
def vmul(v, A):
    return [sp.expand(sum(v[i]*A[i, j] for i in range(15))) for j in range(15)]
v0 = eA
v1 = vmul(v0, N)
v2 = vmul(v1, N)
v3 = vmul(v2, N)
c = [sp.expand(lam**n * (v0[j] + n*v1[j]/lam + sp.binomial(n,2)*v2[j]/lam**2 + sp.binomial(n,3)*v3[j]/lam**3)) for j in range(15)]

# project to 5 types on {0,1,2}
def proj(vec):
    res = {}
    for pi, part in enumerate(PARTS):
        r3 = canon((part[0], part[1], part[2]))
        res[r3] = sp.expand(res.get(r3, sp.Integer(0)) + vec[pi])
    return res
pr = proj(c)
A_ = pr.get((0,1,2), sp.Integer(0))
B_ = pr.get((0,0,1), sp.Integer(0))
Bp = pr.get((0,1,1), sp.Integer(0))
E_ = pr.get((0,1,0), sp.Integer(0))
D_ = pr.get((0,0,0), sp.Integer(0))
Delta = sp.expand(B_*Bp + B_*E_ + Bp*E_ + E_**2 + A_*E_ - A_*D_)
print('Delta(K4n) =', sp.factor(sp.simplify(Delta)))
print('A=', sp.factor(A_)); print('B=', sp.factor(B_)); print('D=', sp.factor(D_))
