# -*- coding: utf-8 -*-
"""In-place correction of R2187-A after adversarial review: W(z) is NOT a
local-factor partition function.  Exact real-rootedness obstruction.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2187fix.md')

OLD_I = r'''$\log W_K$ 是**局部因子 CSP（1-定向）配分函数**的最高次系数，定向熵 $\log w(A)=\sum_C\log w_C$ 是**分量可加量**（聚合物展开候选）；两侧都转成局部对象，绕开 Kahn 与 Bethe 插值。$22$ 个图上二阶差分分解残差 $\le3.6\times10^{-15}$.'''
NEW_I = r'''$\log W_K$ 是带权计数的最高次系数，定向熵 $\log w(A)=\sum_C\log w_C$ 是**分量可加量**（聚合物展开候选）。【勘误 D-367：$w(A)$ 依赖 A 的分量结构，$W(z)$ **不是**逐点局部因子乘积——$272$ 图上经 sympy Sturm 全不实根，而任何 $\prod_v(1+z\alpha_v)$ 型局部因子乘积（$\alpha_v\ge0$）必全实负根，故 1-定向重数不可局部分解；这是 §2.6 畸变 $\sigma(c)$ 的代数解释。真正局部可分解的是 $Q(z)=\prod_v(1+z d_v)$（每点独立选出边、目标任意），其系数 $Q_k=e_k(d)$ 与 $W_k$ 无恒等式（本条 (iii)）。】$22$ 个图上二阶差分分解残差 $\le3.6\times10^{-15}$.'''

OLD_IV = r'''$(U)$ 侧对 $W(z)$ 走 §2.6 的 VIABLE 局部因子插值（1-定向 CSP），$(L)$ 侧需定向熵 $\frac1n\log\mathbb E_{\mu_K}[w]$ 的显式率，两者在 $K=\kappa_qn$ 处的平衡即 $(L)$.'''
NEW_IV = r'''$(U)$ 侧**不能**对 $W(z)$ 直接走插值（(i) 勘误 D-367）；可用的局部因子模型是 $Q(z)=\prod_v(1+z d_v)$，但它不数伪森林集、不直接给 $N_k$；$(L)$ 侧需定向熵 $\frac1n\log\mathbb E_{\mu_K}[w]$ 的显式率，平衡式仍为 (i).'''

OLD_LATEST = r'''并行 OPEN 路线为带定向权重生成函数 $W(z)=\sum_Aw(A)z^{\vert A\vert}$ 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 平衡（R2187-A(i)，局部因子 CSP 加分量可加定向熵）'''
NEW_LATEST = r'''并行 OPEN 路线为带定向权重生成函数 $W(z)=\sum_Aw(A)z^{\vert A\vert}$ 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 平衡（R2187-A(i)，分量可加定向熵；$W(z)$ 经 D-367 判非局部因子）'''

ERRATUM_112 = r'''R2187-A(i) 的「$W(z)$ 是局部因子 CSP 配分函数」 → D-367 判假并就地更正：$W(z)$ 在 $272$ 图上经 sympy Sturm 全不实根，而 $\prod_v(1+z\alpha_v)$（$\alpha_v\ge0$）必全实负根，故 $w(A)=2^{u(A)}\prod_{\text{树分量}}\vert C\vert$ 不可分解为逐点局部因子；§2.6 的畸变 $\sigma(c)$ 由此获得代数解释。真正局部可分解的是 $Q(z)=\prod_v(1+zd_v)$，其系数与 $W_k$ 无恒等式。R2187-A 的恒等式、补偿律、no-go 群与状态不变。'''

REVIEW_ADD = r'''【R2187 弧审稿追加（D-367）：本弧最重的硬伤是 (i) 把 $W(z)$ 误标为局部因子 CSP 配分函数——$w(A)$ 含 $\prod_{\text{树分量}}\vert C\vert$，是全局分量量；$272$ 图全不实根严格否定 $\prod_v(1+z\alpha_v)$ 型分解（Newton 必要性）。故 (iv) 的「$(U)$ 侧走插值」不成立，已就地删除；本弧的净价值收缩为「精确恒等式 + 补偿律 + 实根性/矩阵/乘积三类 no-go + 畸变的代数解释」，不构成绕过已判死路线的新机制。升档路径相应改为：先给 $w(A)$ 的显式全局修正因子（使 $Q(z)$ 与 $W(z)$ 的率差可算），再谈插值。改进以通过本审查为准。】

'''


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8'))
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    s = replace_once(s, OLD_I, NEW_I, 'R2187(i)')
    s = replace_once(s, OLD_IV, NEW_IV, 'R2187(iv)')
    s = replace_once(s, OLD_LATEST, NEW_LATEST, '0.0 latest')

    a113 = '\n\n### 11.3 口径与实现踩坑'
    assert s.count(a113) == 1
    s = s.replace(a113, '\n\n' + ERRATUM_112 + a113, 1)

    # put the added review immediately before 12, after the earlier R2187 review
    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW_ADD + a12, 1)

    # the R2187 block changed length; recompute its own delta
    a = s.find('**R2187-A（')
    b = s.find('\n## 7 严格上界机器')
    blk = s[a:b].strip('\n')
    L = blk.count('\n') + 1
    B = len((blk + '\n').encode('utf-8'))
    m = re.search(r'（Δ行 \+\d+，ΔB \+\d+）', blk)
    assert m
    s = s[:a] + s[a:b].replace(m.group(0), '（Δ行 +%d，ΔB +%d）' % (L, B), 1) + s[b:]
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('D-367') >= 3
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R2187 delta (+%d,+%d) | dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             L, B, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
