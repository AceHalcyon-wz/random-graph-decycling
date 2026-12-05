r"""r1677_u5.py : full j-edge union spectrum U_u^(j) for j=1..5 (u=j..2j) via brute force, plus
exact factorial moments E[(e(S))_j] j=1..5 and the nine standard graph coordinates (R1640 conventions).
usage: r1677_u5.py d n G seed outjson
Theory (R1641): for ANY graph with m edges and any k,
  E[(e(S))_j] = j! * sum_u c_u U_u^(j),  c_u=(k)_u/(n)_u,
and the spectrum obeys sum_u U_u = C(m,j), sum_u u U_u = sum_v [C(m,j)-C(m-d_v,j)]."""
import sys, itertools, importlib.util, os, json, time, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sw', os.path.join(HERE, 'r1639a_swapint.py'))
sw = importlib.util.module_from_spec(spec); spec.loader.exec_module(sw)
Rng = sw.Rng; build_regular = sw.build_regular; rings = sw.rings

def main():
    d, n, G, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    k = d * n // (2 * d - 2)
    rng = Rng(seed); rows = []; t0 = time.time()
    for gi in range(G):
        adj, Elist = build_regular(n, d, rng)
        E = [(min(u, v), max(u, v)) for (u, v) in Elist]
        m = len(E)
        T3, T4, K4 = rings(adj, n)
        C4 = T4 + 3 * K4
        # ---- exact factorial moments E[(e(S))_j], j=1..5
        F = np.zeros(6); cnt = 0
        for comb in itertools.combinations(range(n), k):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            cnt += 1; q = 1.0
            for j in range(1, 6):
                q *= (e - j + 1); F[j] += q
        F /= cnt
        # ---- full union spectrum
        vmask = [(1 << u) | (1 << v) for (u, v) in E]
        U = [[0] * (2 * j + 1) for j in range(6)]
        for j in range(1, 6):
            Uj = U[j]
            for comb in itertools.combinations(range(m), j):
                z = 0
                for t in comb:
                    z |= vmask[t]
                Uj[z.bit_count()] += 1
        # ---- nine standard coordinates
        tv = [0] * n
        for (u, v) in E:
            c = (adj[u] & adj[v]).bit_count()
            tv[u] += c; tv[v] += c
        tv = [x // 2 for x in tv]
        BOW = sum(t * (t - 1) // 2 for t in tv)
        N5 = N6 = 0
        for comb in itertools.combinations(range(n), 4):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 5: N5 += 1
            elif e == 6: N6 += 1
        C5 = 0
        for comb in itertools.combinations(range(n), 5):
            S = set(comb); e = sum(1 for (u, v) in E if u in S and v in S)
            if e == 5: C5 += 1
        C6 = P6 = TR6 = 0
        for comb in itertools.combinations(range(n), 6):
            S = set(comb)
            deg = [sum(1 for (u, v) in E if (u in S and v in S) and (u == w or v == w)) for w in comb]
            e = sum(deg) // 2
            if e == 6:
                if max(deg) == 2: C6 += 1
            elif e == 5:
                if max(deg) <= 2: P6 += 1
                else: TR6 += 1
        # ---- spectrum constraint checks
        chk = []
        for j in range(1, 6):
            s1 = sum(U[j][u] for u in range(2 * j + 1))
            s2 = sum(u * U[j][u] for u in range(2 * j + 1))
            exp2 = sum(math.comb(m, j) - math.comb(m - d, j) for _ in range(n))
            chk.append([s1 - math.comb(m, j), s2 - exp2])
        rows.append(dict(gi=gi, F=list(F[1:6]), U=[U[j][0:2 * j + 1] for j in range(1, 6)],
                         chk=chk, T3=T3, C4=C4, C5=C5, N5=N5, N6=N6, BOW=BOW, C6=C6, P6=P6, TR6=TR6,
                         m=m, k=k))
        if gi == 0:
            print('  first U4..U10=%s C5=%d F5=%.4f' % (U[5][4:11], C5, F[5]), flush=True)
    json.dump(dict(d=d, n=n, k=k, m=rows[0]['m'], G=G, seed=seed, secs=time.time() - t0, rows=rows), open(out, 'w'))
    print('DONE %s d=%d n=%d G=%d secs=%.1f' % (out, d, n, G, time.time() - t0), flush=True)

if __name__ == '__main__':
    main()