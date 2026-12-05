"""R2093: path-transfer move. For a bad pair (F,G), transfer the u-v (or v-w, u-w) path of G into F."""
import sys
from collections import defaultdict
sys.path.insert(0, '.')
from arm_2076 import forests, clsmask, OK


def path_edges(n, E, G, a, b):
    adj = defaultdict(list)
    for i in range(len(E)):
        if (G >> i) & 1:
            x, y = E[i]
            adj[x].append((y, i)); adj[y].append((x, i))
    prev = {a: None}; dq = [a]
    while dq:
        x = dq.pop(0)
        if x == b: break
        for y, i in adj[x]:
            if y not in prev:
                prev[y] = (x, i); dq.append(y)
    if b not in prev: return None
    out = 0; cur = b
    while prev[cur] is not None:
        p, i = prev[cur]; out |= 1 << i; cur = p
    return out


def analyse(name, n, E, u, v, w):
    FS = forests(n, E)
    cls = {mk: clsmask(n, E, mk, u, v, w) for mk in FS}
    by = {}
    for mk in FS: by.setdefault(cls[mk], []).append(mk)
    if not by.get('1') or not by.get('5'):
        print(name, 'degenerate'); return
    term = []
    for (a, b) in ((u, v), (v, w), (u, w)):
        try: term.append(E.index((a, b)))
        except ValueError:
            try: term.append(E.index((b, a)))
            except ValueError: term.append(None)
    bad = term_cov = path_cov = both = 0
    for F in by.get('1', []):
        for G in by.get('5', []):
            bad += 1
            t = any(i is not None and ((G >> i) & 1) and not ((F >> i) & 1) and
                    (clsmask(n, E, F | (1 << i), u, v, w, True),
                     clsmask(n, E, G & ~(1 << i), u, v, w, True)) in OK for i in term)
            if t:
                term_cov += 1; both += 1; continue
            p = False
            for (a, b) in ((u, v), (v, w), (u, w)):
                P = path_edges(n, E, G, a, b)
                if P and (P & F) == 0:
                    if (clsmask(n, E, F | P, u, v, w, True),
                        clsmask(n, E, G & ~P, u, v, w, True)) in OK:
                        p = True; break
            if p: path_cov += 1; both += 1
    print(f'{name}: bad={bad} terminal={term_cov} extra_path={path_cov} covered={both} ({100*both//max(bad,1)}%)')


if __name__ == '__main__':
    K4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    W4 = [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]
    K33 = [(a,3+b) for a in range(3) for b in range(3)]
    C7 = [(i,(i+1)%7) for i in range(7)]
    Q3 = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    analyse('C7', 7, C7, 0, 1, 3)
    analyse('K4', 4, K4, 0, 2, 3)
    analyse('W4', 5, W4, 0, 1, 2)
    analyse('K33', 6, K33, 0, 1, 3)
    analyse('Q3', 8, Q3, 0, 1, 6)
