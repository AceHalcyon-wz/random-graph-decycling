# -*- coding: utf-8 -*-
"""Repair control-character corruption introduced by non-raw LaTeX strings (R2317 status)."""
import io, re
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2317_20261106_111552.md'
s = io.open(P, encoding='utf-8', newline='').read()
b = io.open(B, encoding='utf-8', newline='').read()
n_vt = s.count('\x0bert'); n_tab = s.count('17\to0'); n_bs = s.count('\x08ar')
s = s.replace('\x0bert', '\\vert')
s = s.replace('17\to0', '17\\to0')
s = s.replace('\x08ar', '\\bar')
# recompute delta and refresh the R2317-A delta line
dl = s.count('\n') - b.count('\n'); db = len(s.encode('utf-8')) - len(b.encode('utf-8'))
s, n = re.subn(r'\(Δ行 \+11, ΔB \+[0-9]+\)', '(Δ行 +%d, ΔB +%d)' % (dl, db), s, count=1)
assert n == 1
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
ctrl = [(i, ord(c)) for i, c in enumerate(s) if ord(c) < 32 and c != '\n']
print('fixed vt', n_vt, 'tab', n_tab, 'bs', n_bs, 'delta', dl, db, 'ctrl_left', ctrl)
print('pipes', s.count('|'), 'dollars_even', s.count('$') % 2 == 0)
