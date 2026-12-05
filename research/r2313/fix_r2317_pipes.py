# -*- coding: utf-8 -*-
"""Fix pipe violations and refresh the R2317-A delta line."""
import io, os, shutil, time

P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2317_20261106_111552.md'
shutil.copy2(P, P + '.bak2')
with io.open(P, 'r', encoding='utf-8', newline='') as f:
    s = f.read()
with io.open(B, 'r', encoding='utf-8', newline='') as f:
    b = f.read()
n0 = s.count('|')
s = s.replace(r'|R|', r'\vert R\vert').replace(r'|B|', r'\vert B\vert')
assert s.count('|') == 0, s.count('|')
# refresh delta line
import re
new_lines = s.count('\n'); new_bytes = len(s.encode('utf-8'))
dl = new_lines - b.count('\n'); db = new_bytes - len(b.encode('utf-8'))
s2 = re.sub(r'\(Δ行 \+11, ΔB \+4850\)', '(Δ行 +%d, ΔB +%d)' % (dl, db), s, count=1)
assert s2 != s
with io.open(P, 'w', encoding='utf-8', newline='\n') as f:
    f.write(s2)
print('pipes_before', n0, 'after', s2.count('|'))
print('OLD', b.count('\n'), len(b.encode('utf-8')), 'NEW', s2.count('\n'), len(s2.encode('utf-8')), 'delta', s2.count('\n')-b.count('\n'), len(s2.encode('utf-8'))-len(b.encode('utf-8')))
