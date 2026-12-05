"""R2013: deep-case exchange move for MTP.

Deep case (in the slot bijection): F second forest with e,f in F' and v~w inside F.
Candidate move:  h on the v-w path Q of F, h not in F', F'+h acyclic
                 (F1,F2) = (F'+h, F+f-h).
Checks: lands in type I with e notin F2, usage preserved, injective.
"""
import random
from collections import defaultdict, deque

def forests(n, E):
    out = []
    for m in range(1 << len(E)):
        par = list(range(n))
        def find(z):
            while par[z] != z:
                par[z] = par[par[z]]; z = par[z]
            return z
        ok = True
        for i, (a, b) in enumerate(E):
            if (m >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False; break
                par[ra] = rb
        if ok:
            out.append(m)
    return out

def is_forest(n, E, m):
    par = list(range(n))
    def find(z):
        while par[z] != z:
            par[z] = par[par[z]]; z = par[z]
        return z
    for i, (a, b) in enumerate(E):
        if (m >> i) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                return False
            par[ra] = rb
    return True

def path_edges(n, E, Fmask, src, dst):
    adj = defaultdict(list)
    for i, (a, b) in enumerate(E):
        if (Fmask >> i) & 1:
            adj[a].append((b, i)); adj[b].append((a, i))
    parent = {src: (None, None)}
    dq = deque([src])
    while dq:
        x = dq.popleft()
        for y, i in adj[x]:
            if y not in parent:
                parent[y] = (x, i); dq.append(y)
    if dst not in parent:
        return None
    out = []; cur = dst
    while cur != src:
        px, ix = parent[cur]; out.append(ix); cur = px
    return out

def thirds(E, ie, jf):
    e1, e2 = E[ie], E[jf]
    com = set(e1) & set(e2)
    if len(com) != 1:
        return None
    v = next(iter(com))
    u = e1[0] if e1[1] == v else e1[1]
    w = e2[0] if e2[1] == v else e2[1]
    return u, v, w

def usage_key(n, E, m1, m2, ie, jf):
    return tuple(((m1 >> i) & 1) + ((m2 >> i) & 1) for i in range(len(E)) if i not in (ie, jf))

def deep_analysis(n, E, ie, jf):
    u, v, w = thirds(E, ie, jf)
    fl = forests(n, E)
    deep = 0; movefail = 0; badland = 0
    img = {}
    collis = 0
    same_as_nondeep = 0
    for Fp in fl:
        if not ((Fp >> ie) & 1 and (Fp >> jf) & 1):
            continue
        for F in fl:
            Q = path_edges(n, E, F, v, w)
            if Q is None:
                continue          # non-deep (F doesn't connect v,w)
            deep += 1
            cand = [h for h in Q if h not in (ie, jf) and not ((Fp >> h) & 1)
                    and is_forest(n, E, Fp | (1 << h))]
            if not cand:
                movefail += 1
                continue
            h = min(cand)
            F1 = Fp | (1 << h)
            F2 = (F | (1 << jf)) & ~(1 << h)
            if not (is_forest(n, E, F1) and is_forest(n, E, F2)
                    and ((F1 >> ie) & 1) and ((F2 >> jf) & 1) and not ((F2 >> ie) & 1)):
                badland += 1
                continue
            if usage_key(n, E, F1, F2, ie, jf) != usage_key(n, E, F, Fp, ie, jf):
                badland += 1
                continue
            key = (F1, F2)
            if key in img:      # a collision means non-injective (on canonical min-rule)
                collis += 1
            img[key] = (F, Fp)
    return dict(deep=deep, movefail=movefail, badland=badland, collis=collis, imgs=len(img))

if __name__ == '__main__':
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    W5 = [(i, (i + 1) % 5) for i in range(5)] + [(i, 5) for i in range(5)]
    C5 = [(i, (i + 1) % 5) for i in range(5)]
    Dia = [(0, 2), (2, 3), (3, 1), (0, 1), (1, 2)]
    K33 = [(a, 3 + b) for a in range(3) for b in range(3)]
    tests = [('K4', 4, K4), ('W5', 6, W5), ('C5', 5, C5), ('Dia', 4, Dia), ('K33', 6, K33)]
    rng = random.Random(11)
    for _ in range(10):
        n = rng.randint(5, 6)
        allp = [(a, b) for a in range(n) for b in range(a + 1, n)]
        E = rng.sample(allp, rng.randint(n, len(allp)))
        tests.append(('r%d_%d' % (n, len(E)), n, E))
    for nm, n, E in tests:
        T = M = B = C = D = I = 0
        for ie in range(len(E)):
            for jf in range(len(E)):
                if jf <= ie:
                    continue
                t = thirds(E, ie, jf)
                if t is None:
                    continue
                r = deep_analysis(n, E, ie, jf)
                T += 1; M += r['movefail']; B += r['badland']; C += r['collis']; D += r['deep']; I += r['imgs']
        print('%s pairs %d deep %d movefail %d badland %d collis %d imgs %d' % (nm, T, D, M, B, C, I))
