"""R2146 independent gate: leaf duality and R_top identity at n=22/24."""
import sys
import numpy as np
sys.path.insert(0, 'research/finiten')
from r2146_top import analyze, er_edges

if __name__ == '__main__':
    cases = [(22, 3, 2203), (22, 10, 2210), (24, 3, 2403), (24, 6, 2406),
             (24, 10, 2410)]
    bad = 0
    for (n, c, seed) in cases:
        E = er_edges(n, c, seed)
        Nk, Hk, Ek, kmax = analyze(n, E)
        k = kmax - 1
        mism = [(j, int(Hk[j]), int(Ek[j + 1])) for j in range(kmax)
                if Hk[j] != Ek[j + 1]]
        bad += len(mism)
        R1 = np.log(Nk[k] / Nk[kmax])
        R2 = np.log((Ek[kmax] / Nk[kmax]) / (Hk[k] / Nk[k]))
        print(f'n={n} c={c} s={seed}: kmax={kmax} duality_mismatch={len(mism)} '
              f'R_top={R1:.9f} log(ell/h)={R2:.9f} absdiff={abs(R1 - R2):.2e}',
              flush=True)
        if mism:
            print('  MISMATCH', mism[:6], flush=True)
    print('TOTAL duality mismatches', bad, flush=True)
