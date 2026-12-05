"""R2037: 3-connected gate for the three-vertex form and the T-identity (background, time-capped).

For random 3-connected H (vertex connectivity >= 3 verified) and random triples (u,v,w) with
uv, vw not in E(H):
  (a) Delta3 = R^{uv}R^{vw} + Z R^{uw} - 2 Z D  has no negative coefficients;
  (b) T-identity  Delta3 = Z_uv Z_vw + Z_uw (Z - Z_5) - Z_5 Z_1  holds identically.
"""
import sys, random, itertools, time
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, psub_dict, forests_masks
from conn_2035 import conn_sums


def conn_ok(n, E, s, t):
    adj = defaultdict(list)
    for (a, b) in E:
        adj[a].append(b)
        adj[b].append(a)
    seen = {s}
    st = [s]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                st.append(y)
    return t in seen


def is_3conn(n, E):
    if n < 4:
        return False
    if not conn_ok(n, E, 0, 1):
        return False
    for a in range(n):
        for b in range(a + 1, n):
            E2 = [e for e in E if a not in e and b not in e]
            # connectivity after removing a,b
            adj = defaultdict(list)
            for (x, y) in E2:
                adj[x].append(y)
                adj[y].append(x)
            rest = [x for x in range(n) if x != a and x != b]
            if not rest:
                continue
            seen = {rest[0]}
            st = [rest[0]]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        st.append(y)
            if any(r not in seen for r in rest):
                return False
    return True


def case(n, E, u, v, w):
    labels = list(range(len(E)))
    slot = {i: i for i in range(len(E))}
    nv = len(E)
    m = len(E)
    Zp = defaultdict(int)
    cls = {t: defaultdict(int) for t in ['1', 'uv', 'uw', 'vw', '5']}
    for mask in forests_masks(n, E):
        key = [0] * nv
        for i in range(m):
            if (mask >> i) & 1:
                key[i] += 1
        k = tuple(key)
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i in range(m):
            if (mask >> i) & 1:
                a, b = E[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {c: find(c) for c in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        if same == (True, True, True):
            tag = '5'
        elif same == (True, False, False):
            tag = 'uv'
        elif same == (False, True, False):
            tag = 'uw'
        elif same == (False, False, True):
            tag = 'vw'
        else:
            tag = '1'
        Zp[k] += 1
        cls[tag][k] += 1
    Z = dict(Zp)
    Z1, Zuv, Zuw, Zvw, Z5 = [dict(cls[t]) for t in ['1', 'uv', 'uw', 'vw', '5']]
    Zc, RS = conn_sums(n, E, labels, slot, nv, [(u, v), (v, w), (u, w), (u, v, w)])
    A = pmul_dict(RS[(u, v)], RS[(v, w)])
    B = pmul_dict(Zc, RS[(u, w)])
    C = pmul_dict(Zc, RS[(u, v, w)])
    Dlt = {}
    for k in set(A) | set(B) | set(C):
        val = A.get(k, 0) + B.get(k, 0) - 2 * C.get(k, 0)
        if val:
            Dlt[k] = val
    ZmZ5 = psub_dict(Z, Z5)
    t1 = pmul_dict(Zuv, Zvw)
    t2 = pmul_dict(Zuw, ZmZ5)
    t3 = pmul_dict(Z5, Z1)
    rhs = {}
    for k in set(t1) | set(t2) | set(t3):
        val = t1.get(k, 0) + t2.get(k, 0) - t3.get(k, 0)
        if val:
            rhs[k] = val
    okT = (rhs == Dlt)
    okD = all(x >= 0 for x in Dlt.values())
    return okT, okD


def rand_graph(rng, n, m):
    allE = [(a, b) for a in range(n) for b in range(a + 1, n)]
    for _ in range(400):
        rng.shuffle(allE)
        E = allE[:m]
        if is_3conn(n, E):
            return E
    return None


if __name__ == '__main__':
    rng = random.Random(20261031)
    t0 = time.time()
    T = BAD = ID = 0
    graphs = 0
    while time.time() - t0 < 420 and graphs < 30:
        n = rng.randint(7, 9)
        m = min(n * (n - 1) // 2, max((3 * n + 1) // 2, rng.randint(n + 2, 14)))
        E = rand_graph(rng, n, m)
        if E is None:
            continue
        graphs += 1
        ES = set(tuple(sorted(e)) for e in E)
        cand = [(u, v, w) for (u, v, w) in itertools.permutations(range(n), 3)
                if tuple(sorted((u, v))) not in ES and tuple(sorted((v, w))) not in ES]
        rng.shuffle(cand)
        for (u, v, w) in cand[:6]:
            okT, okD = case(n, E, u, v, w)
            T += 1
            ID += okT
            BAD += (not okD)
            if not okD:
                print('NEG', n, E, (u, v, w), flush=True)
        if graphs % 5 == 0:
            print('progress graphs=%d triples=%d neg=%d tid=%d t=%d' %
                  (graphs, T, BAD, ID, time.time() - t0), flush=True)
    print('DONE graphs=%d triples=%d neg=%d Tidentity=%d t=%d' %
          (graphs, T, BAD, ID, time.time() - t0), flush=True)
