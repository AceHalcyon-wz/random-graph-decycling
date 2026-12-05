"""R2137-B: refined test -- A/B bookkeeping coefficient identity and injection conflicts.

Slots: A-pairs.  Preimages: all B-pairs (F in class 1).  Identity on B cap A;
path-crossing map on bad pairs (F in 1, G with v~w).  Conflict types:
 (C1) two bad pairs share one image;
 (C2) a bad pair's image has F' in class 1 (so it lies in B cap A and still claims its own identity slot);
 also report duplicate total (identity + path images).
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from r2137_path import acyclic, comp_of, cls_of, path_vw, forests


def pmul(P, Q):
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            k = tuple(sorted(a + b))
            R[k] = R.get(k, 0) + ca * cb
    return R


def padd(*Ps):
    R = {}
    for P in Ps:
        for k, c in P.items():
            R[k] = R.get(k, 0) + c
    return {k: c for k, c in R.items() if c}


def run(name, n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    sums = {c: {} for c in ('1', 'uv', 'vw', 'uw', '5')}
    z10 = {}
    z01 = {}
    z00 = {}
    z11 = {}
    for F in Fs:
        m = tuple(sorted(F))
        c = cls[F]
        sums[c][m] = sums[c].get(m, 0) + 1
        z00[m] = z00.get(m, 0) + 1
        if c in ('1', 'uw', 'vw'):
            z10[m] = z10.get(m, 0) + 1
        if c in ('1', 'uv', 'uw'):
            z01[m] = z01.get(m, 0) + 1
        if c == '1':
            z11[m] = z11.get(m, 0) + 1
    Delta = padd(pmul(z10, z01), {k: -c for k, c in pmul(z00, z11).items()})
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    stat = {'buckets': len(buckets), 'coef_mismatch': 0, 'C1': 0, 'C2': 0,
            'dup_total': 0, 'bad': 0, 'slots': 0, 'pre': 0}
    ex1 = []
    ex2 = []
    for mu, pairs in buckets.items():
        A = 0
        B = 0
        bad_imgs = {}
        id_imgs = {}
        n_bad_F1 = 0
        for (F, G) in pairs:
            cf = cls[F]
            cg = cls[G]
            inA = cf in ('1', 'uw', 'vw') and cg in ('1', 'uv', 'uw')
            if cf == '1':
                B += 1
                if inA:
                    id_imgs[(tuple(sorted(F)), tuple(sorted(G)))] = 1
                    A += 1
                else:
                    stat['bad'] += 1
                    P = path_vw(n, E, G, v, w)
                    compf = comp_of(n, E, F)
                    cross = [i for i in P if compf[E[i][0]] != compf[E[i][1]]]
                    e = cross[-1]
                    Fp = tuple(sorted(F | {e}))
                    Gp = tuple(sorted(G - {e}))
                    bad_imgs[(Fp, Gp)] = bad_imgs.get((Fp, Gp), 0) + 1
                    if cls[frozenset(Fp)] == '1':
                        stat['C2'] += 1
                        n_bad_F1 += 1
                        if len(ex2) < 3:
                            ex2.append(([E[i] for i in F], [E[i] for i in G], E[e]))
                    A += 1
            elif inA:
                A += 1
        # coefficient check
        coef = Delta.get(mu, 0)
        if coef != A - B:
            stat['coef_mismatch'] += 1
        stat['slots'] += A
        stat['pre'] += B
        for k, c in bad_imgs.items():
            if c > 1:
                stat['C1'] += 1
                if len(ex1) < 3:
                    ex1.append((k[0], k[1], c))
        # total duplicates: union of identity and path images
        tot = {}
        for k in id_imgs:
            tot[k] = tot.get(k, 0) + 1
        for k, c in bad_imgs.items():
            tot[k] = tot.get(k, 0) + c
        stat['dup_total'] += sum(1 for c in tot.values() if c > 1)
    print(f'{name}: buckets={stat["buckets"]} pre(B)={stat["pre"]} slots(A)={stat["slots"]} '
          f'coef-mismatch={stat["coef_mismatch"]} | bad={stat["bad"]} '
          f'C1(shared path image)={stat["C1"]} C2(image in B)={stat["C2"]} '
          f'dup_total={stat["dup_total"]}')
    for t in ex1:
        print('   C1:', [E[i] for i in t[0]], [E[i] for i in t[1]], 'multiplicity', t[2])
    for t in ex2:
        print('   C2:', t)


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
