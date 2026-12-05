"""R1967 probe: adversarial search for S_1 = H_1(H) - H_1(H-g) + H_1(H/g) < 0."""
import sys, itertools, random
sys.path.insert(0, '.')
from type_engine import five_types
from cone_edges_phi_verify import contract_full
from phi_convention import five_term
from second_shell_electrical import connected


def fivevec(n, edges, u, v, w):
    return [[int(x) for x in p] for p in five_types(n, edges, u, v, w)]


def min_s1(n, edges):
    best = None
    for gi in range(len(edges)):
        a, b = edges[gi]
        verts = list(range(n))
        for u, v, w in itertools.permutations(verts, 3):
            if (u in (a, b)) + (v in (a, b)) + (w in (a, b)) > 1:
                continue
            n2, e2, img = contract_full(n, edges, gi)
            cH = fivevec(n, edges, u, v, w)
            cC = fivevec(n2, e2, img[u], img[v], img[w])
            P = [int(x) for x in five_term(cH, cC)]
            tP = [0] + P
            s1 = tP[2 * n - 5] if 2 * n - 5 < len(tP) else 0
            if best is None or s1 < best[0]:
                best = (s1, gi, (u, v, w))
    return best


def main():
    rng = random.Random(77)
    gb = None
    for n in [5, 6, 7]:
        allp = list(itertools.combinations(range(n), 2))
        for restart in range(4):
            m = rng.randint(n, min(len(allp), n + 5))
            edges = rng.sample(allp, m)
            if not connected(n, edges):
                continue
            cur = min_s1(n, edges)
            if cur is None:
                continue
            for it in range(120):
                cand = edges[:]
                if rng.random() < 0.6:
                    e = rng.choice(cand); f = rng.choice(allp)
                    if f not in cand:
                        cand.remove(e); cand.append(f)
                else:
                    e = rng.choice(allp)
                    if e in cand:
                        cand.remove(e)
                    else:
                        cand.append(e)
                if len(cand) < n or not connected(n, cand):
                    continue
                b = min_s1(n, cand)
                if b is None:
                    continue
                if b[0] < cur[0]:
                    edges, cur = cand, b
            if gb is None or cur[0] < gb[0]:
                gb = (cur[0], n, sorted(edges), cur[1], cur[2])
                print('best S1 %.0f n=%d edges=%s g=%s term=%s' % (gb[0], gb[1], gb[2], gb[2][gb[3]], gb[4]), flush=True)
    print('FINAL', gb)


if __name__ == '__main__':
    main()
