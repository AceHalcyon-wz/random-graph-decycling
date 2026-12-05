# -*- coding: utf-8 -*-
import io, re
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
B = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\decycling_before_r2317_20261106_111552.md'
s = io.open(P, encoding='utf-8', newline='').read()
b = io.open(B, encoding='utf-8', newline='').read()
pat = chr(9) + 'heta'
n = s.count(pat)
s = s.replace(pat, chr(92) + 'theta')
dl = s.count('\n') - b.count('\n'); db = len(s.encode('utf-8')) - len(b.encode('utf-8'))
s, k = re.subn(r'\(Δ行 \+11, ΔB \+[0-9]+\)', '(Δ行 +%d, ΔB +%d)' % (dl, db), s, count=1)
assert k == 1
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
ctrl = [(i, ord(c)) for i, c in enumerate(s) if ord(c) < 32 and c != '\n']
print('replaced', n, 'delta', dl, db, 'ctrl_left', ctrl, 'pipes', s.count('|'))
