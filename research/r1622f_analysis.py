# -*- coding: utf-8 -*-
# r1622f_analysis.py : numbers for R1622
import re, json, math
def rd(p):
    return open(p, 'r', encoding='utf-8', errors='replace').read()
log = rd('logs/r1622a_cycle_d4.log')
# per-ell ratio_ell blocks
blocks = re.split(r'(?m)^=== ', log)
tab = {}
for b in blocks[1:]:
    m = re.match(r'n=(\d+) d=4 k=(\d+) G=(\d+)\s+EX_1=([\d.]+)\s+ratio_1=([\d.]+)  C_1=\(r1-1\)sqrt\(n\)=([\d.]+)\s+<l>=([\d.]+)', b)
    if not m: continue
    n = int(m.group(1))
    rows = re.findall(r'(?m)^\s+EX_(\d+)=\s*([\d.]+)\s+f_(\d+)=\s*([\d.]+)\s+ratio_(\d+)=([\d.]+)\s+C=([-\d.]+)', b)
    tab[n] = dict(EX1=float(m.group(4)), r1=float(m.group(5)), C1=float(m.group(6)), ml=float(m.group(7)),
                  rows=[(int(a), float(c), float(bb), float(d)) for (a, c, bb, d) in [(r[0], r[4], r[1], r[3]) for r in rows]])
for n in sorted(tab):
    print('n=%d EX_1=%.3f ratio_1=%.5f C_1=%.4f <l>=%.3f' % (n, tab[n]['EX1'], tab[n]['r1'], tab[n]['C1'], tab[n]['ml']))
print()
L = sorted({l for n in tab for (l, f, ex, C) in tab[n]['rows'] if l <= 8})
print('%-4s' % 'ell', ''.join('%8d' % n for n in sorted(tab)))
for l in L:
    out = []
    for n in sorted(tab):
        v = [x for x in tab[n]['rows'] if x[0] == l]
        out.append('%8.3f' % v[0][3] if v else '%8s' % '-')
    print('%-4d' % l, ''.join(out))
print()
print('f_ell table (d=4):')
for l in L:
    out = []
    for n in sorted(tab):
        v = [x for x in tab[n]['rows'] if x[0] == l]
        out.append('%8.4f' % v[0][1] if v else '%8s' % '-')
    print('%-4d' % l, ''.join(out))
print()
# pf vs edge channel: exponential rates and unicyclic fraction
edge = {12: 12.12, 15: 26.83, 18: 57.11, 21: 127.28, 24: 287.64, 27: 639.40}
pf = {12: 9.97, 15: 16.60, 18: 27.91, 21: 46.11, 24: 78.88, 27: 131.03}
def slope(d):
    xs = sorted(d); ys = [math.log(d[x]) for x in xs]
    nn = len(xs); mx = sum(xs) / nn; my = sum(ys) / nn
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
print('exponential rate edge=%.4f pf=%.4f' % (slope(edge), slope(pf)))
print('%-4s %8s %8s %8s' % ('n', 'EX_e', 'EX_pf', 'p_unicyc'))
for n in sorted(edge):
    print('%-4d %8.2f %8.2f %8.4f' % (n, edge[n], pf[n], pf[n] / edge[n]))
print('fit ln(p_unicyc) slope = %.4f' % slope({n: pf[n] / edge[n] for n in pf}))
print()
# Corr and N_eff from R1621 high precision c1 series
c1 = {12: (1.0875, 0.0026, 9.97), 15: (1.0808, 0.0031, 16.60), 18: (1.0788, 0.0033, 27.91),
      21: (1.0716, 0.0038, 46.11), 24: (1.0637, 0.0051, 78.88), 27: (1.0588, 0.0109, 131.03)}
print('%-4s %8s %8s %8s %8s' % ('n', 'ratio_1', '1/EX', 'Corr', 'N_eff'))
Neff = {}
for n in sorted(c1):
    r, se, EX = c1[n]
    corr = (r - 1.0) - 1.0 / EX
    Neff[n] = 1.0 / (r - 1.0)
    print('%-4d %8.5f %8.5f %8.5f %8.2f' % (n, r, 1.0 / EX, corr, Neff[n]))
print('fit ln N_eff slope = %.4f' % slope(Neff))
print('Corr*sqrt(n): %s' % ', '.join('%d:%.4f' % (n, ((c1[n][0] - 1.0) - 1.0 / c1[n][2]) * math.sqrt(n)) for n in sorted(c1)))
