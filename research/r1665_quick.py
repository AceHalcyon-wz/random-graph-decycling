import json, glob, numpy as np
res = json.load(open('logs/r1661_m4fit.json'))
print('%-3s %-3s | %-22s %-22s %-22s' % ('d','n','E4 res (T3)','E4 res (T3,T4)','E4 res (+K4)'))
for rd in res:
    if rd['d'] != 3: continue
    f = rd['E4']['fit']
    print('%-3d %-3d | %-22.3e %-22.3e %-22.3e  K4sd=%.3f' % (rd['d'], rd['n'], f[0]['maxabs_rel'], f[1]['maxabs_rel'], f[2]['maxabs_rel'], rd['sd']['K4']))
# verify U4^{(4)} decomposition on the smoke file (5 graphs)
D = json.load(open('logs/r1663_smoke.json'))
d, n, nE = D['d'], D['n'], D['nE']
print('\nU4^{(4)} check (d=%d n=%d): U4_4 vs T4 + 3(d-2)T3 + 15K4 ; U4_5..8 residual vs (T3,T4)' % (d, n))
for r in D['rows']:
    U = {int(u): v for u, v in r['U4'].items()}
    T3, T4, K4 = r['T3'], r['T4'], r['K4']
    pred4 = T4 + 3*(d-2)*T3 + 15*K4
    print('  T3=%d T4=%d K4=%d | U4_4=%d pred=%d | U4_5=%s U4_6=%s U4_7=%s U4_8=%s' % (
        T3, T4, K4, U.get(4,0), pred4, U.get(5), U.get(6), U.get(7), U.get(8)))
# closed-form B table for d=3..12 using b(d) from doc line 99
b = {3:0.24999,4:0.33333,5:0.37844,6:0.42262,7:0.46002,8:0.49190,9:0.51949,10:0.54365,11:0.56505249,12:0.58418461}
print('\nd : x=1-b(d) : B_inf = 6 x^3 (1-x)^3')
for d in sorted(b):
    x = 1-b[d]
    print('  %2d : %.5f : %.6f' % (d, x, 6*x**3*(1-x)**3))
