# -*- coding: utf-8 -*-
"""Atomic doc update for R2143."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2143.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2142-A。', '最新 R = R2143-A。', 'hdr')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''
R2143-A（商图形式的 $n=5$ 抽样门；COMPUTATIONALLY_VERIFIED）：R2141-A 的恒等式在 $n=5$、$m\in\{6,7,8\}$ 的 $100$ 个随机标号图（seed $20261101$）上取全部 $60$ 个有序三元组，共 $6\,000$ 例零失配。故商图形式已过两级门：$n\le4$ 穷举（$1\,584$ 例）与 $n=5$ 抽样（$6\,000$ 例，$m/\!\binom n2=0.6$–$0.8$）。脚本 `r2143_n5.py`（research/finiten；Δ行 $+2$，ΔB $+$约 $700$）。
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

n1 = s.count('\n')
s = s.replace('本文统计：约 2057 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
