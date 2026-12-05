# -*- coding: utf-8 -*-
import re, math
def rd(p): return open(p,'r',encoding='utf-8',errors='replace').read()
log = rd('logs/r1622a_cycle_d4.log')
blocks = re.split(r'(?m)^=== ', log)
tab = {}
for b in blocks[1:]:
    m = re.match(r'n=(\d+) d=4 k=(\d+) G=(\d+)\s+EX_1=([\d.]+)\s+ratio_1=([\d.]+)', b)
    if not m: continue
    n = int(m.group(1))
    rows = re.findall(r'(?m)^\s+l=\s*(\d+) EX=\s*([\d.]+) f=\s*([\d.]+) ratio=([\d.]+)\+-([\d.]+) C_l=\(r-1\)sqrt\(n\)=\+?([-\d.]+)', b)
    tab[n] = dict(EX1=float(m.group(4)), r1=float(m.group(5)),
                  rows=[(int(r0), float(r1_), float(r2), float(r3), float(r4), float(r5)) for (r0, r1_, r2, r3, r4, r5) in rows])
ns = sorted(tab)
print('n:', ns)
for l in [3,4,5,6,7,8]:
    print('C_l l=%d: ' % l + ' '.join('%d:%.3f' % (n, next((x[5] for x in tab[n]['rows'] if x[0]==l), float('nan'))) for n in ns))
print()
for l in [3,4,5,6]:
    print('f_l l=%d: ' % l + ' '.join('%d:%.4f' % (n, next((x[2] for x in tab[n]['rows'] if x[0]==l), float('nan'))) for n in ns))
print()
for l in [3,4,5]:
    print('EX_l l=%d: ' % l + ' '.join('%d:%.3f' % (n, next((x[1] for x in tab[n]['rows'] if x[0]==l), float('nan'))) for n in ns))
def loglog_slope(d):
    xs = sorted(d); ys = [math.log(d[x]) for x in xs]; lx = [math.log(x) for x in xs]
    n = len(xs); mx = sum(lx)/n; my = sum(ys)/n
    return sum((a-mx)*(b-my) for a,b in zip(lx,ys))/sum((a-mx)**2 for a in lx)
Neff = {12:11.43,15:12.38,18:12.69,21:13.97,24:15.70,27:17.01}
print('N_eff log-log slope = %.3f' % loglog_slope(Neff))
# exponential rate fits
def slope(d):
    xs = sorted(d); ys=[math.log(d[x]) for x in xs]; n=len(xs); mx=sum(xs)/n; my=sum(ys)/n
    return sum((a-mx)*(b-my) for a,b in zip(xs,ys))/sum((a-mx)**2 for a in xs)
print('rate edge=%.4f pf=%.4f  ratio of rates=%.3f' % (slope({12:12.12,15:26.83,18:57.11,21:127.28,24:287.64,27:639.40}), slope({12:9.97,15:16.60,18:27.91,21:46.11,24:78.88,27:131.03}), 0))
# unicyclic fraction fit
p = {12:0.8226,15:0.6187,18:0.4887,21:0.3623,24:0.2742,27:0.2049}
print('ln(p_unicyc) slope=%.4f' % slope(p))
# overlap-run decomposition of excess (c1 rows)
ov = {12:(0.0820,0.1033),15:(0.0793,0.0634),18:(0.0680,0.0387),21:(0.0728,0.0245),24:(0.0845,0.0146)}
print('%-4s %8s %8s %8s %8s' % ('n','excess','diag','Corr','Corr/excess'))
for n in sorted(ov):
    e, dg = ov[n]; print('%-4d %8.4f %8.4f %8.4f %8.4f' % (n, e, dg, e-dg, (e-dg)/e))
print('Corr*sqrt(n): %s' % ', '.join('%d:%.3f' % (n, (ov[n][0]-ov[n][1])*math.sqrt(n)) for n in sorted(ov)))
