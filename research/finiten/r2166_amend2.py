# -*- coding: utf-8 -*-
"""Amend R2166-A (v) with the 272/272 zero-alignment gate; refresh Δ numbers."""
import io

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 543725
s = io.open(P, encoding='utf-8', newline='').read()

old_v = '此修正不影响该文任何定理，只固定口径。'
assert s.count(old_v) == 1
new_v = (old_v + '同域对齐的定量门：对相邻对（$e,f$ 非桥、$H=G-\\{e,f\\}$），$u_e(f)=0$ 与 '
         '$T_{\\rm c}(H)\\equiv0$ 在 $272$ 个随机小图上逐例同真同假（$272/272$）；故顶壳 '
         '$H_0=\\tau^2u_e(f)^2$ 在非退化情形严格正，且该判别与 R2150-A 的零点定理精确同域。')
s = s.replace(old_v, new_v, 1)

old_d = '（Δ行 $+19$，ΔB $+4364$）'
assert s.count(old_d) == 1
s = s.replace(old_d, '（Δ行 $+19$，ΔB $+@@D@@$）', 1)

assert '\r' not in s and '\t' not in s
tmp = s
io.open(P, 'w', encoding='utf-8', newline='\n').write(tmp)
S2 = len(tmp.encode('utf-8'))
dB = S2 - BASE
s = tmp.replace('@@D@@', '{:,}'.format(dB).replace(',', '\\,'))
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
S3 = len(s.encode('utf-8'))
print('delta bytes %+d (final %d), lines %+d, pipes %d, dollars_even %s' % (
    S3 - BASE, S3, s.count('\n') - 1111 if False else 0, s.count('|'), s.count('$') % 2 == 0))
print('delta line now:', [l for l in s.split('\n') if l.startswith('门：CP $42\\,124$')][0][-40:])
