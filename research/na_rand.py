"""Randomised large-scale probe for gamma >= alpha on 2-connected graphs."""
import random, sys
from fractions import Fraction
from na_probe import check_graph


def is_2conn(n, E):
    adj = {i: set() for i in range(n)}
    for i, j in E:
        adj[i].add(j); adj[j].add(i)
    if any(len(adj[i]) < 2 for i in range(n)):
        return False
    for r in range(n):
        s = next(x for x in range(n) if x != r)
        seen = {s}; st = [s]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y != r and y not in seen:
                    seen.add(y); st.append(y)
        if len(seen) != n - 1:
            return False
    return True


def main():
    n = int(sys.argv[1]); cnt = int(sys.argv[2]); m = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    rng = random.Random(seed)
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    ts = [Fraction(j, 20) for j in range(1, 20)] + [Fraction(1, 100), Fraction(99, 100)]
    worst = None; checked = 0; found = 0
    for _ in range(cnt):
        E = rng.sample(allp, m)
        if not is_2conn(n, E):
            continue
        found += 1
        r = check_graph(n, E, ts, quad_only=True)
        if r is None:
            continue
        checked += 1
        d, t, e, p = r
        if worst is None or d < worst[0]:
            worst = (d, list(E), t, e, p)
        if d < 0:
            print('VIOLATION n=%d E=%s t=%s e=%s pair=%s d=%s' % (n, sorted(E), t, e, p, float(d)), flush=True)
    print('n=%d m=%d seed=%d found2conn=%d checked=%d min=%s' %
          (n, m, seed, found, checked, None if worst is None else float(worst[0])), flush=True)
    if worst:
        print('  argmin E=%s t=%s e=%s pair=%s d=%s' % (sorted(worst[1]), worst[2], worst[3], worst[4], float(worst[0])), flush=True)


if __name__ == '__main__':
    main()
