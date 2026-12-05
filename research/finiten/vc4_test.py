import itertools, random, json, sys
import numpy as np

# Vertex-cover-4 transfer test: states = partitions of {0,1,2,3} (15 states).
# Terminals u=0,v=1,w=2 must satisfy uv, vw non-edges; uw,uz,vz,wz may be edges of H.
# Every other vertex has neighbourhood S subset {0,1,2,3}.

def partitions(n):
    out = []
    def rec(i, blocks):
        if i == n:
            out.append(tuple(blocks)); return
        for b in range(max(blocks) + 2 if blocks else 1):
            rec(i + 1, blocks + [b])
    rec(0, [])
    return out

PARTS4 = partitions(4)
IDX4 = {p: i for i, p in enumerate(PARTS4)}
PARTS3 = partitions(3)
IDX3 = {p: i for i, p in enumerate(PARTS3)}

def merge(part, T):
    # T: set of vertex indices to merge
    if not T: return part
    rep = part[min(T)]
    return tuple(rep if v in T else b for v, b in enumerate(part))

def canon(part):
    # canonicalise block labels (first occurrence order)
    m = {}
    out = []
    for b in part:
        if b not in m: m[b] = len(m)
        out.append(m[b])
    return tuple(out)

def valid(part, T):
    blocks = [part[v] for v in T]
    return len(blocks) == len(set(blocks))

def mat_for(S_mask):
    M = [[[0] for _ in range(15)] for _ in range(15)]
    def add(i, j, poly):
        a = M[i][j]
        L = max(len(a), len(poly))
        a += [0] * (L - len(a))
        for k2, c in enumerate(poly): a[k2] += c
    for pi, part in enumerate(PARTS4):
        for Tmask in range(16):
            T = {k for k in range(4) if (Tmask >> k) & 1}
            if any(not ((S_mask >> k) & 1) for k in T): continue
            if not valid(part, T): continue
            q = canon(merge(part, T))
            add(pi, IDX4[q], [0] * len(T) + [1])
    return M

def matvec(M, v):
    out = []
    for j in range(15):
        acc = [0]
        for i in range(15):
            p = M[i][j]; q = v[i]
            if all(x == 0 for x in q): continue
            r = [0] * (len(p) + len(q) - 1)
            for a, x in enumerate(p):
                if x:
                    for b, y in enumerate(q): r[a + b] += x * y
            L = max(len(acc), len(r)); acc += [0] * (L - len(acc))
            for k, x in enumerate(r): acc[k] += x
        out.append(acc)
    return out

def edge_step(v, a, b):
    # optional inclusion of edge {a,b}; skip or include (weight t) if a,b in different blocks
    out = [x[:] for x in v]
    for pi, part in enumerate(PARTS4):
        if all(x == 0 for x in v[pi]): continue
        if part[a] == part[b]: continue
        q = canon(merge(part, {a, b}))
        qi = IDX4[q]
        p = [0, 1]
        q2 = v[pi]
        r = [0] * (len(p) + len(q2) - 1)
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q2): r[i + j] += x * y
        L = max(len(out[qi]), len(r)); out[qi] += [0] * (L - len(out[qi]))
        for k, x in enumerate(r): out[qi][k] += x
    return out

def project5(v):
    # sum state polynomial over partitions, grouped by restriction to {0,1,2}
    res = {p: [0] for p in PARTS3}
    for pi, part in enumerate(PARTS4):
        r3 = canon((part[0], part[1], part[2]))
        L = max(len(res[r3]), len(v[pi])); res[r3] += [0] * (L - len(res[r3]))
        for k, x in enumerate(v[pi]): res[r3][k] += x
    return res

def types_to_delta(res):
    # order: A=all separate (0,1,2 distinct blocks), B=uv|w, B'=vw|u, E=uw|v, D=all
    def poly(p): return res.get(p, [0])
    A = poly((0, 1, 2)); B = poly((0, 0, 1)); Bp = poly((0, 1, 1)); E = poly((0, 1, 0)); D = poly((0, 0, 0))
    def mul(p, q):
        r = [0] * (len(p) + len(q) - 1)
        for i, x in enumerate(p):
            if x:
                for j, y in enumerate(q): r[i + j] += x * y
        return r
    def add(p, q, s=1):
        L = max(len(p), len(q)); p = p + [0] * (L - len(p)); q = q + [0] * (L - len(q))
        return [x + s * y for x, y in zip(p, q)]
    d1 = add(mul(add(B, E), add(Bp, E)), mul(A, add(D, E, -1)), -1)
    return d1

def run_profile(profile, edges_fixed, tvals=(0.5, 1, 2, 5)):
    v = [[1] if i == 0 else [0] for i in range(15)]  # empty graph: all separate
    for (a, b) in edges_fixed:
        v = edge_step(v, a, b)
    for S_mask, cnt in profile.items():
        M = mat_for(S_mask)
        for _ in range(cnt):
            v = matvec(M, v)
    res = project5(v)
    d = types_to_delta(res)
    ok = all(x >= 0 for x in d)
    vals = [sum(c * (t ** i) for i, c in enumerate(d)) for t in tvals]
    return ok, all(x >= 0 for x in vals), d

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    bad = 0; badv = 0; ex = None; tested = 0
    fixed_choices = [(), ((0, 2),), ((0, 3),), ((1, 3),), ((2, 3),), ((0, 2), (0, 3)), ((0, 3), (1, 3), (2, 3)), ((0, 2), (2, 3))]
    for _ in range(trials):
        # choose S masks from the 16; allow only those avoiding uv and vw edges
        prof = {}
        for S in range(16):
            if (S & 0b0011) == 0b0011:  # contains u and v -> edge uv not allowed
                continue
            if (S & 0b0110) == 0b0110:  # contains v and w -> edge vw not allowed
                continue
            prof[S] = rng.randint(0, 2)
        if sum(prof.values()) == 0:
            continue
        fixed = rng.choice(fixed_choices)
        # fixed edges must not create uv or vw: uv=(0,1), vw=(1,2) never in fixed_choices
        ok, okv, d = run_profile(prof, fixed)
        tested += 1
        if not ok:
            bad += 1
            if ex is None: ex = {'prof': {str(k): v for k, v in prof.items()}, 'fixed': fixed, 'd': d}
        if not okv:
            badv += 1
    print(json.dumps({'tested': tested, 'coeff_bad': bad, 'value_bad': badv, 'ex': ex}))
