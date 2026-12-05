import numpy as np, json, sys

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
    d = {}; out = []
    for x in p:
        if x not in d: d[x] = len(d)
        out.append(d[x])
    return tuple(out)
T3 = {(0,1,2):0,(0,0,1):1,(0,1,1):2,(0,1,0):3,(0,0,0):4}
L = np.zeros((5, 15))
for pi, part in enumerate(PARTS):
    L[T3[canon(part[:3])], pi] += 1

def mat_numeric(S, tval):
    M = np.zeros((15, 15))
    for pi, part in enumerate(PARTS):
        for Tmask in range(16):
            T = [k for k in range(4) if (Tmask >> k) & 1]
            if any(not ((S >> k) & 1) for k in T): continue
            bl = [part[k] for k in T]
            if len(bl) != len(set(bl)): continue
            rep = part[T[0]] if T else None
            newp = list(part)
            for k in T: newp = [rep if x == part[k] else x for x in newp]
            M[pi, IDX[canon(tuple(newp))]] += float(tval) ** len(T)
    return M

if __name__ == '__main__':
    tvals = [1.0, 0.5, 2.0, 3.0]
    ALLOWED = [S for S in range(16) if not (((S & 1) and (S & 2)) or ((S & 2) and (S & 4)))]
    out = {}
    for tval in tvals:
        res = {}
        for S in ALLOWED:
            M = mat_numeric(S, tval)
            r1 = np.linalg.matrix_rank(L)
            r2 = np.linalg.matrix_rank(np.vstack([L, L @ M]))
            res[S] = [int(r1), int(r2)]
        out[str(tval)] = res
    json.dump(out, open('decycling_results/vc4_lumping.json', 'w'), indent=0)
    print(json.dumps(out))
