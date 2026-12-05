# -*- coding: utf-8 -*-
"""Atomic doc update for R2144."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2144.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2143-A。', '最新 R = R2144-A。', 'hdr')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''
R2144-A（$(U)$ 斜率半边机制判据的余量序列与外推交叉点；HEURISTIC）：把 R1090/R1091 的机制判据 $c\kappa_q\lesssim\beta^*(c)$ 的四组已刊常数并置，余量 $\beta^*/(c\kappa_q)$ 为 $16.92$（$c=3$，$\beta^*=44$ 为退化上限值、$c\kappa_q=2.60$）、$7.35$（$c=4$，$23.14/3.15$）、$4.07$（$c=6$，$15.97/3.92$）、$2.51$（$c=10$，$12.97/5.16$）。对 $\ln(\text{余量})$ 与 $\ln c$ 做线性外推（斜率 $-1.58$、截距 $4.57$）得余量穿 $1$ 处 $c\approx18$。诚实项：$c=3$ 的 $\beta^*$ 是退化上限（非危机值），且 $c=8$ 的 $\beta^*=16.53>c=6$ 的 $15.97$ 非单调，故该外推只表明“机制在中等 $c$ 之外不可靠”，不构成 $\ge18$ 的证伪；与 H-c（$(U)$ 侧 $6$–$12$ 倍余量对 $(L)$ 侧零渐近证据）方向一致。本条不含新计算，全部为已刊常数上的算术与外推。（Δ行 $+3$，ΔB $+$约 $1\,100$）
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

n1 = s.count('\n')
s = s.replace('本文统计：约 2057 行', f'本文统计：约 {n1} 行')
s = s.replace('本文统计：约 2059 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
