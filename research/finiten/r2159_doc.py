# -*- coding: utf-8 -*-
"""Round update 3: R2159-A audit (nonempty qualifier in R2139-A) + D-363 + §0.0."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2159.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, BK)

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = '''
R2159-A（承重臂引理 R2139-A 的量词审计：需“非空”限定；PROVED-更正）：R2139-A(i) 原文为“任意 $A\\subseteq P_{mv}$ 使 $F\\cup A$ 无圈时 $G\\setminus A$ 的类为 $uw$”，对 $A=\\varnothing$ 为假（此时 $G\\setminus A=G$ 类 $5$，像格 $({\\rm cl}F,5)$ 不在 GOOD）；R2139-A(ii) 同病（$m=v$、$A=\\varnothing$ 时类 $5$ 而非 $vw$）。补上“$A\\ne\\varnothing$”即真：$G$ 中 $v$–$m$ 路唯一，删去该臂上任一边即断开 $v$ 与 $m$，而 $u$、$w$ 的臂不变故 $u\\sim w$ 仍成立，于是 $G\\setminus A$ 的类恒为 $uw$（$m=v$ 时 $u$-臂同理给 $vw$）。门：四图 $63/1\\,037/6\\,492/6\\,000$ 个“坏类且臂上存在横穿边”对，非空单边版本全部命中正确类（$0$ 失败）；而 $A=\\varnothing$ 的反例在每个图上都存在（$63/1\\,062/6\\,624/6\\,096$ 对）。读数不受影响：R2139-B/R2156 的臂族证书均搬移至少一条边，故全部计数与结论不变；仅引理陈述须加词。与旧结论关系：D-363 登记于 §11.2；R2139-A 保留 `PROVED`（补词后）。（Δ行 $+5$，ΔB $+1\\,720$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

OLD = '最新 R = R2158-A。'
assert s.count(OLD) == 1
s = s.replace(OLD, '最新 R = R2159-A。', 1)

OLD2 = 'D-362（R2157-A）：q-随机簇的正关联仅对 $q\\ge1$ 成立（三角形、$q=1/2$、等权：$P(e_1e_2)-P(e_1)P(e_2)=-12/529$），故 $p_e=qt_e/(1+qt_e)$ 加 FKG 的证明链在 $q<1$ 失效；R1725-D 降 GAP。'
assert s.count(OLD2) == 1
s = s.replace(OLD2, OLD2 + 'D-363（R2159-A）：R2139-A 的“任意 $A\\subseteq P_{mv}$”须改为“$A\\ne\\varnothing$”；$A=\\varnothing$ 给类 $5$ 而非 $uw$（$m=v$ 的 $u$-臂版同理）。', 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %d->%d (%+d), lines %d->%d (%+d), pipes %d' % (n0, n1, n1-n0, l0, l1, l1-l0, s.count('|')))
