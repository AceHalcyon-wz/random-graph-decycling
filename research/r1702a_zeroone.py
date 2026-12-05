"""R1702-A: exact 0-1 matrix counts N(r) vs the configuration count N_0,
testing the two-sided collision law  ln(N/N_0) = -mu + O((mu+mu^2)/R),
mu = (d-1) * sum_a (r_a)_2 / (2(M-1)),  M = dR.

Independent brute force (enumerate all label assignments of M labelled stubs
to columns with prescribed column sums) validates the DP on tiny cases.
"""
import math, json, sys, time, itertools
from collections import Counter
sys.stdout.reconfigure(encoding='utf-8')

# ---------- DP (copy of the counting kernel used in r2092_coef.py) ----------
def comps(lst, dmax, total):
    def gen(j, rem):
        if rem == 0:
            yield ()
            return
        if j > dmax:
            return
        mx = min(lst[j], rem)
        for t in range(mx + 1):
            for rest in gen(j + 1, rem - t):
                yield ((j, t),) + rest
    return gen(1, total)

def count_dp(colsums, rowsums):
    """# 0-1 matrices with given column sums (colsums) and row sums (rowsums)."""
    st = [0] * (max(rowsums) + 1)
    for v in rowsums:
        st[v] += 1
    cur = {tuple(st): 1}
    for q in colsums:
        if q == 0:
            continue
        nxt = {}
        for s, w in cur.items():
            lst = list(s)
            for ch in comps(lst, len(lst) - 1, q):
                mult = 1
                for j, t in ch:
                    mult *= math.comb(lst[j], t)
                if mult == 0:
                    continue
                new = lst[:]
                for j, t in ch:
                    new[j] -= t
                    new[j - 1] += t
                key = tuple(new)
                nxt[key] = nxt.get(key, 0) + w * mult
        cur = nxt
    fin = [0] * (max(rowsums) + 1)
    fin[0] = len(rowsums)
    return cur.get(tuple(fin), 0)

def Nmat(r, d, R):
    """N = # 0-1 matrices, R rows all of sum d, column sums r."""
    return count_dp([d] * R, list(r))

def N0(r, d, R):
    M = d * R
    return math.factorial(M) // (math.prod(math.factorial(x) for x in r) * math.factorial(d) ** R)

def mu_of(r, d, R):
    M = d * R
    return (d - 1) * sum(x * (x - 1) for x in r) / (2 * (M - 1))

# ---------- independent brute force (label assignments) ----------
def brute(r, d, R):
    """Enumerate all assignments of M labelled stubs (d per row) to columns with
    column sums r; count those with no two stubs of a row in the same column."""
    M = d * R
    labels = []
    for a, ra in enumerate(r):
        labels += [a] * ra
    total = 0
    good = 0
    stub_row = []
    for b in range(R):
        stub_row += [b] * d
    for perm in set(itertools.permutations(labels)):
        w = 1  # each DISTINCT arrangement is one assignment (stubs are labelled by position)
        total += w
        ok = True
        for b in range(R):
            seen = set()
            for s in range(b * d, (b + 1) * d):
                a = perm[s]
                if a in seen:
                    ok = False
                    break
                seen.add(a)
            if not ok:
                break
        if ok:
            good += w
    return good, total

if __name__ == '__main__':
    out = {}
    print('=== T0 independent brute force vs DP (tiny cases) ===')
    tests = [((2, 2, 2), 3, 2), ((2, 1, 1, 1, 1), 3, 2), ((2, 2), 2, 2), ((3, 1, 1, 1), 3, 2)]
    for r, d, R in tests:
        if sum(r) != d * R:
            print('  skip (budget)', r, d, R); continue
        t0 = time.time()
        good, total = brute(r, d, R)
        Ndp = Nmat(r, d, R)
        # good = N * (d!)^R  =>  N = good/(d!)^R
        Nbf = good / math.factorial(d) ** R
        print('  r=%-12s d=%d R=%d  total=%d  good=%d  N_bf=%.6f  N_dp=%d  %s  (%.1fs)' % (
            str(r), d, R, total, good, Nbf, Ndp, 'OK' if abs(Nbf - Ndp) < 1e-9 else 'MISMATCH', time.time() - t0))
        out.setdefault('brute', []).append([r, d, R, total, good, Nbf, Ndp])
        assert total == math.factorial(d * R) // math.prod(math.factorial(x) for x in r)

    print()
    print('=== T1 families: ln(N/N0) vs -mu, and the residual decay ===')
    fam = {
        'A_all2_d4':   (4, lambda R: [2] * (2 * R)),
        'B_31_d4':     (4, lambda R: [3] * R + [1] * R),
        'C_extreme_d4':(4, lambda R: [4] * R + [0] * R),
        'D_210_d3':    (3, lambda R: [2] * R + [1] * R + [0] * R),
        'E_mix_d4':    (4, lambda R: [4] * (R // 2) + [2] * R + [0] * (R // 2)),
        'F_d3_mix':    (3, lambda R: [3] * (R // 2) + [1] * (R // 2) + [2] * (R // 2)),
    }
    tab = {}
    for tag, (d, gen) in fam.items():
        rows = []
        print('-- %s (d=%d)' % (tag, d))
        for R in [4, 6, 8, 10, 12, 16, 20, 24, 30, 40, 60]:
            r = gen(R)
            if sum(r) != d * R or min(r) < 0 or max(r) > d:
                continue
            t0 = time.time()
            N = Nmat(r, d, R)
            if N == 0:
                continue
            lnP = math.log(N) - math.log(N0(r, d, R))
            mu = mu_of(r, d, R)
            res = lnP + mu
            rows.append(dict(R=R, k=len(r), lnP=lnP, mu=mu, res=res, t=time.time() - t0))
            print('   R=%-3d k=%-3d lnP=%+.6f  -mu=%+.6f  res=%+.6f  (mu*R=%.3f)  [%.1fs]' % (
                R, len(r), lnP, -mu, res, mu * R, time.time() - t0))
            sys.stdout.flush()
        tab[tag] = rows
    out['families'] = tab

    print()
    print('=== T2 worst-case mu over admissible r and the uniform bound test ===')
    for d in [3, 4, 5, 6]:
        print('  d=%d  mu_max(limit)=(d-1)^2/2=%.4f  e^{-mu_max}=%.6f' % (d, (d - 1) ** 2 / 2, math.exp(-(d - 1) ** 2 / 2)))
    print('  extremal family r=[d]^R + [0]^R achieves mu -> (d-1)^2/2 (fraction (d-2)/d at r=d)')
    tab5 = []
    for R in [4, 6, 8, 12, 16, 20, 24, 30]:
        r = [5] * R + [0] * R
        if sum(r) != 5 * R:
            continue
        N = Nmat(r, 5, R)
        if N == 0:
            continue
        lnP = math.log(N) - math.log(N0(r, 5, R))
        mu = mu_of(r, 5, R)
        tab5.append(dict(R=R, lnP=lnP, mu=mu, res=lnP + mu))
        print('   d=5 extremal R=%-3d lnP=%+.6f  -mu=%+.6f  res=%+.6f  ratio=e^{res}=%.6f  bound e^{-8}=%.6f' % (
            R, lnP, -mu, lnP + mu, math.exp(lnP + mu), math.exp(-8.0)))
        sys.stdout.flush()
    out['d5_extreme'] = tab5

    print()
    print('=== T3 1/R law of the residual  res = lnP + mu ===')
    out['fits'] = {}
    for tag, rows in tab.items():
        pts = [(x['R'], x['res']) for x in rows if x['R'] >= 8]
        if len(pts) < 3:
            continue
        # weighted-ish LSQ on basis (1/R, 1/R^2)
        s1 = sum(1.0 / R for R, _ in pts); s2 = sum(1.0 / R ** 2 for R, _ in pts)
        s3 = sum(1.0 / R ** 3 for R, _ in pts); s4 = sum(1.0 / R ** 4 for R, _ in pts)
        y1 = sum(y / R for R, y in pts); y2 = sum(y / R ** 2 for R, y in pts)
        det = s2 * s4 - s3 * s3
        a = (y1 * s4 - y2 * s3) / det
        b = (y2 * s2 - y1 * s3) / det
        rms = math.sqrt(sum((y - (a / R + b / R ** 2)) ** 2 for R, y in pts) / len(pts))
        # pure 1/R fit
        a1 = y1 / s2
        rms1 = math.sqrt(sum((y - a1 / R) ** 2 for R, y in pts) / len(pts))
        print('  %-14s res = %.4f/R + %.3f/R^2 (rms %.2e) | pure %.4f/R (rms %.2e) | max|res|*R=%.2f' % (
            tag, a, b, rms, a1, rms1, max(abs(y) * R for R, y in pts)))
        out['fits'][tag] = dict(a=a, b=b, rms=rms, a1=a1, rms1=rms1)

    json.dump(out, open('logs/r1702a_zeroone.json', 'w', encoding='utf-8'), indent=1)
    print('saved logs/r1702a_zeroone.json')

# ---------- T4 random r sweep: uniformity of the 1/R law ----------
if __name__ == '__main__':
    import random
    random.seed(20261025)
    print()
    print('=== T4 random admissible r sweep (d=4, k=2R; d=3, k=3R) ===')
    sweep = []
    for d, kper in [(4, 2), (3, 3)]:
        for R in [10, 16, 24]:
            k = kper * R
            tot = d * R
            for trial in range(12):
                # random composition of tot into k parts, each in [0,d]
                while True:
                    cuts = sorted(random.sample(range(tot + k - 1), k - 1)) if k > 1 else []
                    xs = []
                    prev = -1
                    for c in cuts + [tot + k - 1]:
                        xs.append(c - prev - 1)
                        prev = c
                    if max(xs) <= d:
                        break
                N = Nmat(xs, d, R)
                if N == 0:
                    continue
                lnP = math.log(N) - math.log(N0(xs, d, R))
                mu = mu_of(xs, d, R)
                sweep.append(dict(d=d, R=R, k=k, mu=mu, lnP=lnP, res=lnP + mu, rmax=max(xs)))
    bad = [x for x in sweep if x['res'] > 1e-12]
    print('  n=%d points;  res>0 count=%d;  max res=%.3e  min res=%.3e' % (
        len(sweep), len(bad), max(x['res'] for x in sweep), min(x['res'] for x in sweep)))
    print('  max |res|*R = %.2f ;  max mu = %.3f' % (
        max(abs(x['res']) * x['R'] for x in sweep), max(x['mu'] for x in sweep)))
    for d in (3, 4):
        for R in (10, 16, 24):
            g = [x for x in sweep if x['d'] == d and x['R'] == R]
            if g:
                print('   d=%d R=%-2d  n=%d  res*R in [%.2f, %.2f]  mu in [%.2f, %.2f]' % (
                    d, R, len(g), min(x['res'] * R for x in g), max(x['res'] * R for x in g),
                    min(x['mu'] for x in g), max(x['mu'] for x in g)))
    out['sweep'] = sweep
    json.dump(out, open('logs/r1702a_zeroone.json', 'w', encoding='utf-8'), indent=1)
    print('saved logs/r1702a_zeroone.json (with sweep)')
