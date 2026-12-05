"""R1702-B: random admissible r sweep -- uniformity of ln(N/N0) = -mu + O(1/R)."""
import math, json, sys, random, time
sys.path.insert(0, 'research')
sys.stdout.reconfigure(encoding='utf-8')
from r1702a_zeroone import Nmat, N0, mu_of


def rand_r(d, R, rng):
    """random r in [0,d]^k with sum dR, k = dR/(d-2) (saturation-line budget)."""
    k = d * R // (d - 2)
    assert d * R == (d - 2) * k
    x = [rng.randint(0, d) for _ in range(k)]
    s = sum(x)
    target = d * R
    guard = 0
    while s != target and guard < 400000:
        guard += 1
        if s < target:
            a = rng.randrange(k)
            if x[a] < d:
                x[a] += 1
                s += 1
        else:
            a = rng.randrange(k)
            if x[a] > 0:
                x[a] -= 1
                s -= 1
    return x if s == target else None


if __name__ == '__main__':
    rng = random.Random(20261025)
    rec = []
    print('=== random admissible r sweep ===')
    plan = [(3, (8, 12, 16, 20)), (4, (8, 12, 16, 20)), (5, (9, 12, 15))]
    for d, Rs in plan:
        for R in Rs:
            k = d * R // (d - 2)
            t0 = time.time()
            for _ in range(8):
                r = rand_r(d, R, rng)
                if r is None:
                    continue
                N = Nmat(r, d, R)
                if N == 0:
                    continue
                lnP = math.log(N) - math.log(N0(r, d, R))
                mu = mu_of(r, d, R)
                rec.append(dict(d=d, R=R, k=k, mu=mu, lnP=lnP, res=lnP + mu, rmax=max(r)))
                print('  d=%d R=%-2d k=%-3d mu=%.3f lnP=%+.5f res=%+.5f |res|R=%.2f  [%.1fs]' % (
                    d, R, k, mu, lnP, lnP + mu, abs(lnP + mu) * R, time.time() - t0))
                sys.stdout.flush()
            print('   -- d=%d R=%d done in %.1fs' % (d, R, time.time() - t0))
    pos = [x for x in rec if x['res'] > 1e-12]
    print('points=%d  res>0 count=%d  max|res|R=%.2f  max mu=%.3f' % (
        len(rec), len(pos), max(abs(x['res']) * x['R'] for x in rec), max(x['mu'] for x in rec)))
    json.dump(rec, open('logs/r1702b_sweep.json', 'w', encoding='utf-8'), indent=1)
    print('saved logs/r1702b_sweep.json')
