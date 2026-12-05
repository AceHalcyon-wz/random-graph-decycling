# -*- coding: utf-8 -*-
"""Atomic doc update for R2141."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2141.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2140。', '最新 R = R2141-B。', 'hdr')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''

R2141-A（$\Delta$ 的商图形式；PROVED 加穷举门）：$\Delta_{ef}(H)=Z_{H/uv}\,Z_{H/vw}-Z_{H/uvw}\,Z_H$，其中 $H/a$ 为把 $a$ 的端点粘合（自环剔除）后的多重图、$Z$ 为多变量森林 GF（单项 $x^F$）。证明：由 R2018-A 的商图恒等式三次得 $Z_{u\nsim v}=Z_{H/uv}$、$Z_{v\nsim w}=Z_{H/vw}$、$Z_1=Z_{(H/uv)/vw}=Z_{H/uvw}$，代入 $T_{\rm c}=Z_{u\nsim v}Z_{v\sim w}-Z_1Z$ 即得。门：$n\le4$ 穷举 $1\,584$ 个（图,有序三元组）零失配；$C_5,C_6,W_4,K_{3,3}$、三棱柱、$Q_3$ 六例恒等成立。意义：主靶由此改写为纯图量形式——四个普通森林 GF 在粘合链 $\varnothing\subset\{uv\}\subset\{uv,vw\}$ 上的超模性，不再含类标号；R2136–R2140 的五格记账可由本形式替代表达。脚本 `r2141_quotient.py`（research/finiten）。

R2141-B（单因子控制型充分条件否证；COMPUTATIONALLY_VERIFIED）：记 $Z_3:=Z_{H/uvw}$、$\alpha:=Z_{H/uv}-Z_3$、$\beta:=Z_{H/vw}-Z_3$、$R:=R^{uv}=Z_H-Z_{H/uv}$，则由 R2141-A 得恒等式 $\Delta=Z_3\beta+\alpha\beta-Z_3R$，故 $\beta\succeq R$（或 $\alpha\succeq R$，系数级）即充分。实测该充分条件在 $n\le4$ 的 $1\,584$ 例中失败 $1\,032$（最小反例 $H=\{(0,1),(0,2)\}$ 与 $(\cdot,0,1,2)$：单项 $\{01\}$ 处 $R=1$、$\beta=0$），六图电池亦全部失败，而同期 $\Delta\succeq0$ 在这些例上零违例。故目标不可约化为单因子控制（与 D-319“无乘积形式”一致），$\alpha\beta$ 项与 $Z_3$ 的耦合是本质的。脚本 `r2141_beta.py`。
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

rep(r'证书族须含整路搬移；R2139-B 进一步否证“单臂搬移充分”（$Q_3$ 有 $22$ 与 $7$ 条最小搬移必须跨两臂）。',
    r'证书族须含整路搬移；R2139-B 进一步否证“单臂搬移充分”（$Q_3$ 有 $22$ 与 $7$ 条最小搬移必须跨两臂）。R2141-A 把同一缺口改写成纯图量商图形式（四个森林 GF 的超模性），R2141-B 否证其单因子控制型充分条件。', 'gap97')

n1 = s.count('\n')
s = s.replace('本文统计：约 1999 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
