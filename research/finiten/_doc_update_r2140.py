# -*- coding: utf-8 -*-
"""Atomic doc update for R2140 (closure of the Delta / T_c arc)."""
import io, os, shutil

P = r'd:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
BK = r'd:\Users\15272\Desktop\AI4MATH\logs\backups'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = s.count('\n')
b0 = len(s.encode('utf-8'))
shutil.copy2(P, os.path.join(BK, '随机图去环数_before_R2140.md'))


def rep(a, b, tag, n=1):
    global s
    c = s.count(a)
    assert c == n, (tag, c)
    s = s.replace(a, b)


rep('最新 R = R2139-B。', '最新 R = R2140。', 'hdr')

old_q = r'当前队列（2026-11-02 第十八次改写）：① 跨臂双边搬移族（R2139-B 的形态：一边在 $v$-臂、一边在 $w$-臂）加整臂前缀族，作为桶级 Hall 的完整证书族，并给出合法性判据；② 非紧桶的槽计数加局部修复（$A-B\ge1$）；③ 若两轮内不闭合，收束为独立性陈述与已证族清单，并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。'
new_q = r'当前队列（2026-11-02 第十九次改写，$\Delta/T_{\rm c}$ 弧已收束，R2140）：① 回 P1a 主链——$(U)$ 的 GAP-4（F24 Bethe 第一硬点）与 $(L)$ 的 $(BL)$；② P1b 的 GAP-51*；③ M2 的 $(B)$ 侧常数界。$T_{\rm c}\succeq0$ 作为独立开问题归档，不再占主靶。'
rep(old_q, new_q, 'queue0')

anchor6 = '\n## 6 严格下界机器\n'
block = r'''

R2140（$\Delta/T_{\rm c}$ 弧收束：已证清单、机检边界、残余缺口精确形式；PROVED-文档）：纸面已证——(i) 五格类式 $\Delta=Z_{u\nsim v}Z_{v\sim w}-Z_1Z$ 与召示式 $ab+ac+bc+c^2+cn-ne$ 相同（R2136-A）；(ii) 端点路径切割引理与有序对 A/B 记账（R2137-A/B）；(iii) 整臂搬移引理（R2139-A）。机检已验——(iv) 桶级五格 Hall：$C_5,C_6,W_4,K_{3,3}$、三棱柱及五个多重图宽 $2$ 全过，$Q_3$ 宽 $3$ 全过（含坏桶 $90\,451/90\,451/73\,456$；R2136-C/R2138-B）；(v) $n\le5$ 全图全三元组 $\Delta\succeq0$ 与 $n=6$ 的 $29.4\%$ 覆盖（R1907-C 口径）。已否——(vi) 路径切割族单独 Hall 失败（R2137-C）；(vii) 紧桶不能由 $\mu$ 的无圈性刻画（R2138-A）；(viii) 宽 $2$ 不足（$Q_3$ 失败 $57/57/10$ 桶，R2138-C）；(ix) 单臂族不足（$Q_3$ 有 $22$ 与 $7$ 条最小搬移须跨臂，R2139-B）。残余缺口的精确形式：五格桶级 Hall 的一般证明 $\iff$“每桶在含跨臂组合且大小无界的搬移族上存在完美匹配”，本会话未闭合。$T_{\rm c}\succeq0$ 作为独立开问题归档：本会话未发现其反向蕴含，文献口径下 MTP 是 Kahn $k=2$（2007）的强充分条件而非等价；其纸面证明不在本会话交付范围内。主线回 $(U)$ 与 $(L)$ 的既有缺口。
'''
rep(anchor6, block + '\n## 6 严格下界机器\n', 'append')

old105 = r'队列（R2139-B 改写）：① 跨臂双边搬移加整臂前缀族的桶级 Hall（$Q_3$ 的 $22$ 与 $7$ 条反例给出形态）；② 非紧桶用槽计数加局部修复；③ 收束条款不变。'
new105 = r'队列（R2140 改写）：① $(U)$ GAP-4；② $(L)$ 的 $(BL)$；③ M2 的 $(B)$ 侧。$T_{\rm c}$ 弧归档为独立开问题（R2140）。'
rep(old105, new105, '105')

n1 = s.count('\n')
s = s.replace('本文统计：约 1996 行', f'本文统计：约 {n1} 行')
io.open(P, 'w', encoding='utf-8', newline='').write(s)
n2 = s.count('\n')
b2 = len(s.encode('utf-8'))
print('lines', n0, '->', n2, 'delta', n2 - n0)
print('bytes', b0, '->', b2, 'delta', b2 - b0)
