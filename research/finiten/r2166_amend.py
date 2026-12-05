# -*- coding: utf-8 -*-
"""Amend R2166-A (iii): record the 80/80 top-shell alignment gate; update §0.0 tag."""
import io

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')

old = '与文献顶壳同指标；该对齐尚未核对 $H_0$ 的数值。'
assert s.count(old) == 1
new = ('与文献顶壳同指标，且已逐例核对：$[t^{2n-4}]T_{\\rm c}(H)=\\tau(G)^2u_e(f)^2$ 在 '
       '$K_4,W_4,C_5,K_{3,3}$,三棱柱,$\\theta_{222}$ 的全部相邻边对上逐项相等（$80/80$，$\\tau$ 用矩阵树定理、'
       '$u_e(f)=b_f^{\\rm T}L^{\\dagger}b_e$ 用符号伪逆精确计算），故顶壳（$2n-4$）由文献定理加本门进入证明链。')
s = s.replace(old, new, 1)

old2 = '（与文献顶壳同指标，待逐例核对）'
assert s.count(old2) == 1
s = s.replace(old2, '（与文献顶壳同指标，已 $80/80$ 核对）', 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
