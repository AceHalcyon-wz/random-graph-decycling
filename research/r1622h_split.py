# -*- coding: utf-8 -*-
import re, math
def rd(p): return open(p,'r',encoding='utf-8',errors='replace').read()
log = rd('logs/r1622a_cycle_d4.log')
blocks = re.split(r'(?m)^=== ', log)
for b in blocks[1:]:
    m = re.match(r'n=(\d+) d=4 k=(\d+) G=(\d+)\s+EX_1=([\d.]+)\s+ratio_1=([\d.]+)', b)
    if not m: continue
    n = int(m.group(1)); EX1=float(m.group(4)); r1=float(m.group(5))
    rows = re.findall(r'(?m)^\s+l=\s*(\d+) EX=\s*([\d.]+) f=\s*([\d.]+) ratio=([\d.]+)\+-([\d.]+)', b)
    S = 0.0; fs_ = 0.0
    for (l, EX, f, ratio, se) in rows:
        f = float(f); ratio = float(ratio); S += f*f*(ratio-1.0); fs_ += f*f
    print('n=%2d EX_1=%7.3f ratio_1-1=%.5f  sum f^2=%.5f  same-ell sum=%+.4f  cross=%+.4f  cross/excess=%.2f'
          % (n, EX1, r1-1.0, fs_, S, (r1-1.0)-S, ((r1-1.0)-S)/(r1-1.0)))
