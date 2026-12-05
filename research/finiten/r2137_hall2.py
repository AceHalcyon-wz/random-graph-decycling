"""R2137-C: per-bucket Hall for the path-cut move family.

Slots = A-pairs ( u~|/F v and v~|/G w ).  Preimages = B-pairs ( F in class 1 ).
Allowed edges: identity (if the B-pair already lies in A) or, for bad pairs (G with v~w),
every cut (F+e, G-e) where e is an F-crossing edge on the unique v-w path of G.
Check Kuhn matching per bucket; report failures, and the tight-bucket subset.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from r2137_path import acyclic, comp_of, cls_of, path_vw, forests


def match(adjs, nbad, nslot):
    mt = [-1] * nslot

    def aug(i, seen):
        for j in adjs[i]:
            if seen[j]:
                continue
            seen[j] = True
            if mt[j] == -1 or aug(mt[j], seen):
                mt[j] = i
                return True
        return False
    ok = 0
    for i in range(nbad):
        if aug(i, [False] * nslot):
            ok += 1
    return ok


def run(name, n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    stat = dict(buckets=len(buckets), ok=0, fail=0, nb=0, nbad=0,
                tight_ok=0, tight_fail=0, tight=0)
    fail_ex = []
    for mu, pairs in buckets.items():
        slot_id = {}
        pre = []
        for (F, G) in pairs:
            cf, cg = cls[F], cls[G]
            inA = cf in ('1', 'uw', 'vw') and cg in ('1', 'uv', 'uw')
            if inA:
                slot_id.setdefault((F, G), len(slot_id))
            if cf == '1':
                pre.append((F, G, inA))
        stat['nb'] += len(pre)
        nbad = sum(1 for (F, G, inA) in pre if not inA)
        stat['nbad'] += nbad
        if not pre:
            continue
        # need delta coefficient to know tightness (recompute cheaply from A,B)
        A = len(slot_id)
        B = len(pre)
        tight = (A == B)
        stat['tight'] += 1 if tight else 0
        adjs = []
        for (F, G, inA) in pre:
            ids = []
            if inA:
                ids.append(slot_id[(F, G)])
            else:
                cc = comp_of(n, E, F)
                P = path_vw(n, E, G, v, w)
                cross = [e for e in P if cc[E[e][0]] != cc[E[e][1]]]
                cand = []
                for r in (1, 2):
                    for A in combinations(cross, r):
                        A = frozenset(A)
                        Fp = frozenset(F | A)
                        Gp = frozenset(G - A)
                        if not acyclic(n, E, Fp):
                            continue
                        if cls[Fp] not in ('1', 'uw', 'vw'):
                            continue
                        if cls[Gp] not in ('1', 'uv', 'uw'):
                            continue
                        cand.append((Fp, Gp))
                for img in cand:
                    if img in slot_id:
                        ids.append(slot_id[img])
            adjs.append(sorted(set(ids)))
        got = match(adjs, len(pre), len(slot_id))
        if got == len(pre):
            stat['ok'] += 1
            if tight:
                stat['tight_ok'] += 1
        else:
            stat['fail'] += 1
            if tight:
                stat['tight_fail'] += 1
            if len(fail_ex) < 4:
                fail_ex.append((mu, len(pre), len(slot_id), got))
    print(f'{name}: buckets-with-pre={stat["ok"]+stat["fail"]} ok={stat["ok"]} fail={stat["fail"]} '
          f'| tight-buckets={stat["tight"]} tight-fail={stat["tight_fail"]} '
          f'(B-pairs={stat["nb"]}, bad={stat["nbad"]})')
    for t in fail_ex:
        print('   HALL-FAIL', [E[i] for i in t[0]], 'pre,slot,got=', t[1:])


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
