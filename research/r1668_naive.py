import glob, json, math
import numpy as np

def fall(x, j):
    r = 1.0
    for i in range(j):
        r *= (x - i)
    return r

print('=== U4_4 identity: U4_4 = T4 + 3(d-2)T3 + 15K4 ===')
for f in sorted(glob.glob('logs/r1663_d*.json')):
    D = json.load(open(f)); d = D['d']; rows = D['rows']
    worst = 0.0
    for r in rows:
        U = {int(u): v for u, v in r['U4'].items()}
        pred = r['T4'] + 3*(d-2)*r['T3'] + 15*r['K4']
        worst = max(worst, abs(U.get(4, 0) - pred))
    print('  d=%d n=%d G=%d  max|U4_4 - (T4+3(d-2)T3+15K4)| = %.3e' % (d, D['n'], len(rows), worst))

print('=== naive vs measured coefficients (3rd and 4th moment) ===')
C = json.load(open('logs/r1664_closed.json'))
for rd in C:
    d, n, k = rd['d'], rd['n'], None
    D = json.load(open('logs/r1663_d%d_n%d.json' % (d, rd['n'])))
    k = D['k']; nE = D['nE']
    c = {u: fall(k, u)/fall(n, u) for u in range(2, 8)}
    naive3 = 6*c[3]
    meas3 = rd['fit3']['beta'][1]
    naive4_C4 = 24*c[4]
    meas4 = rd['r4'][2]['beta']
    print('  d=%d n=%d | j=3: naive 6c3=%.4f meas B=%.4f cancel=%.1fx | j=4 C4: naive 24c4=%.4f meas=%.4f cancel=%.1fx | K4 naive 24c4*15=%.2f meas=%.4f' % (
        d, rd['n'], naive3, meas3, naive3/meas3, naive4_C4, meas4[2], naive4_C4/meas4[2], 360*c[4], meas4[3]))
