# -*- coding: utf-8 -*-
"""Atomic doc update for R2142."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2142.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2141-B。', '最新 R = R2142-A。', 'hdr')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''
R2142-A（商图形式与树二分的一致性门；COMPUTATIONALLY_VERIFIED）：用 R2141-A 的商图形式在树上复算 R1846-A 的二分：(i) $v$ 落 $u$–$w$ 路（中位点）时 $\Delta\equiv0$（$u$–$v$–$w$、$v$-中心加悬边、$u$–$v$–$w$ 加尾链、T 形四例，$n=3,4,4,5$，零项）；(ii) $v$ 离中位点（$P_4$ 上 $u=0$、$v=3$、$w=2$）时 $\Delta\ne0$（$4$ 项）。故商图形式与 R1846-A 的“精确平方、零当且仅当 $v$ 为中位点”相容，并排除“树 $\Rightarrow\Delta\equiv0$”这一误读。脚本 `r2142_tree.py`（research/finiten；Δ行 $+2$，ΔB $+744$）。
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

n1 = s.count('\n')
s = s.replace('本文统计：约 2004 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
