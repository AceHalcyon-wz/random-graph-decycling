# -*- coding: utf-8 -*-
"""Restore R2307-A delta line and set the R2317-A delta line to the true document delta."""
import io
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2317_20261106_111552.md'
s = io.open(P, encoding='utf-8', newline='').read()
b = io.open(B, encoding='utf-8', newline='').read()
old_r2317 = '(Δ行 +11, ΔB +4856)'
old_r2307 = '(Δ行 +11, ΔB +4907)'
assert s.count(old_r2317) == 1 and s.count(old_r2307) == 1, (s.count(old_r2317), s.count(old_r2307))
# R2317 delta = true document delta (number width unchanged: 4 digits)
dl = s.count('\n') - b.count('\n'); db = len(s.encode('utf-8')) - len(b.encode('utf-8'))
assert db == 4907, db
s = s.replace(old_r2317, '(Δ行 +11, ΔB +%d)' % db)
# restore R2307's historical line (only occurrence left is the earliest one)
s = s.replace(old_r2307, '(Δ行 +11, ΔB +8106)', 1)
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
print('lines', s.count('\n'), 'bytes', len(s.encode('utf-8')), 'delta', s.count('\n')-b.count('\n'), len(s.encode('utf-8'))-len(b.encode('utf-8')))
print('check', s.count('(Δ行 +11, ΔB +8106)'), s.count('(Δ行 +11, ΔB +4907)'), s.count('|'))
