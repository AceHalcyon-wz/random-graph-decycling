"""R2133c: machine check of the v-arm crossing-transfer lemma.

Lemma: let F in class 1, G in class 5, and let m be the median of u,v,w in G.
If m != v (so the v-arm path(m,v) is nonempty) and e is an edge of that arm whose
endpoints lie in different F-components, then F+e is a forest, class(G-e)=uw, and
(class(F+e), uw) is a good cell with S>=1.
Check every bad pair and every crossing arm edge on a graph battery.
"""
import sys
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of

GOOD = {('1', 'uw'), ('uv', 'uw'), ('vw', 'uw'), ('uw', 'uw')}


def comp_of(n, E, F):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return [f(x) for x in range(n)]


def path_edges(n, E, G, s, t):
    adj = {}
    for i in G:
        a, b = E[i]
        adj.setdefault(a, []).append((b, i))
        adj.setdefault(b, []).append((a, i))
    par = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        for (y, i) in adj.get(x, []):
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if t not in par:
        return None
    out = []
    cur = t
    while cur != s:
        p, i = par[cur]
        out.append(i)
        cur = p
    return out


def median_arms(n, E, G, u, v, w):
    paths = {}
    verts = {}
    for (a, b) in ((u, v), (v, w), (u, w)):
        pe = path_edges(n, E, G, a, b)
        if pe is None:
            return None
        paths[(a, b)] = pe
        vs = {a, b}
        for i in pe:
            vs.add(E[i][0])
            vs.add(E[i][1])
        verts[(a, b)] = vs
    common = verts[(u, v)] & verts[(v, w)] & verts[(u, w)]
    if len(common) != 1:
        return None
    m = list(common)[0]
    arms = {}
    for t in (u, v, w):
        arms[t] = path_edges(n, E, G, m, t) or []
    return m, arms


def run(name, n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    stat = {'mv': 0, 'arms': 0, 'tests': 0, 'ok': 0, 'locked': 0, 'viol': 0, 'viol_ex': []}
    for F in ones:
        cf = comp_of(n, E, F)
        for G in fives:
            md = median_arms(n, E, G, u, v, w)
            if md is None:
                continue
            m, arms = md
            if m == v:
                stat['mv'] += 1
                continue
            arm = arms[v]
            if not arm:
                continue
            stat['arms'] += 1
            cross = [i for i in arm if cf[E[i][0]] != cf[E[i][1]]]
            if not cross:
                stat['locked'] += 1
                continue
            for e in cross:
                stat['tests'] += 1
                F2 = F | {e}
                G2 = frozenset(set(G) - {e})
                c1 = cls_of(n, E, F2, u, v, w)
                c2 = cls_of(n, E, G2, u, v, w)
                if c2 == 'uw' and (c1, c2) in GOOD:
                    stat['ok'] += 1
                else:
                    stat['viol'] += 1
                    if len(stat['viol_ex']) < 3:
                        stat['viol_ex'].append((c1, c2, sorted(F), sorted(G), e))
    print(f'{name}: m=v {stat["mv"]}, v-arm pairs {stat["arms"]}, crossing tests {stat["tests"]}, '
          f'ok {stat["ok"]}, v-locked {stat["locked"]}, violations {stat["viol"]}')
    if stat['viol_ex']:
        print('   ex:', stat['viol_ex'][0])


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'P5c': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)], (0, 1, 4)),
        'theta222': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
