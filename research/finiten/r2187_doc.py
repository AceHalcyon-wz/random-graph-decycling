# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2187-A: one R block, 0.0 (3 lines),
10.5 queue head (new parallel route), 11.6 review increment, 12.10 stats.
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-04_pre_R2187.md')

RBLOCK = r'''
**R2187-A（带定向权重的伪森林生成函数：跳出空腔与 Kahn 的新规范形；PROVED 加 COMPUTATIONALLY_VERIFIED 加 no-go）**

(i) 新对象与精确恒等式（PROVED）：令 $w(A)=2^{u(A)}\prod_{\text{树分量 }C}\vert C\vert$ 为 $G[A]$ 的 A-内出度 $\le1$ 定向数（R2.6/R1681），$W_k=\sum_{A\in\mathcal A_k}w(A)$、$W(z)=\sum_kW_kz^k$. 则精确 $\log W_k=\log N_k+\log\mathbb E_{\mu_k}[w]$，故
$$(L)\iff\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]=o(n).$$
$\log W_K$ 是**局部因子 CSP（1-定向）配分函数**的最高次系数，定向熵 $\log w(A)=\sum_C\log w_C$ 是**分量可加量**（聚合物展开候选）；两侧都转成局部对象，绕开 Kahn 与 Bethe 插值。$22$ 个图上二阶差分分解残差 $\le3.6\times10^{-15}$.

(ii) 权重修复对数凹性（COMPUTATIONALLY_VERIFIED，新机制）：$W_k$ 在 $2\,340$ 个图（$n\le5$ 全图加 ER $n\le8$）与 $22$ 个 $n=10..16$ 图上**普遍 log-concave**；$N_k$ 在 $K_{a,b}$ 的 $4$ 个层（$n=13..16$、$k=4$）失败（R2184-A）. 由 (i) 的二阶差分，这 $4$ 处全部由 $\Delta^2\log\mathbb E_{\mu_k}[w]<0$ **精确补偿**（$4/4$、$W$ 零失败），即定向熵承担 $N_k$ 的高阶非凹项——这是"高阶项精确相消"的逐图可测实例，并把 $W_k$ 定位为 $(U)$ 的替代层比载体.

(iii) 结构 no-go（避免误路）：$W_k$ 与度序列对称函数 $Q_k=e_k(d_1,\dots,d_n)$、主子式族 $\sum_{\vert S\vert=k}\det(A_G[S])$ 与 $\det(I+A_G[S])$、乘积形式 $\prod_v(1+z(1+d_v))$、以及 $\det(I+zM)$（$M\in\{A,D,L,D+A,I+A,I+D,I+L,2I+A,D+I+A,J\}$）均**无恒等式**（$272$ 图上仅 $2$ 个退化空图类匹配）；$W(z)$ 在 $272$ 图上经 sympy Sturm **全不实根**，故 (ii) 的 log-concavity 不由 Newton/实根性解释，指向 Lorentzian 但非实根结构（Mason(1) 类比、AHK 组合 Hodge）. 交错和 $W(-1)=0$ 仅在 $666/1216$ 图成立（$n=3$ 唯一非零是三角形、值 $2$），$(1+z)$ 重数 $\{0:550,1:410,2:53,3:192,4:7,5:3\}$，故不存在普遍的符号对合 Euler 相消.

(iv) 新路线与硬点（OPEN）：$(U)$ 侧对 $W(z)$ 走 §2.6 的 VIABLE 局部因子插值（1-定向 CSP），$(L)$ 侧需定向熵 $\frac1n\log\mathbb E_{\mu_K}[w]$ 的显式率，两者在 $K=\kappa_qn$ 处的平衡即 $(L)$. 硬点：§2.6 的畸变 $\sigma(3)=3.399\times10^{-3}$ 说明 $W$ 与 $Z$ 的率差 $\Theta(n)$，不得把 $W$ 的 Bethe 值直接当 $Z$；超临界 $\kappa_q$ 处聚合物展开撞巨树凝聚（1RSB 障碍）；$W_k$ log-concave 的证明需 Lorentzian 而非 Newton 型工具. 本条不声称 $(L)$ 成立，只给出不依赖已判死路线的新规范形与门.

(v) 状态：$(L)$、$(U)$、Kahn、P1a 不变；主靶仍为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})$（R2186-A），本条登记为并行 OPEN 路线. 与旧结论关系：R2182-A 的相消恒等式、R2183/2184 的层比与反例、R2185/2186 的浓度靶全部不变；本条只引入新对象 $W_k$ 与补偿律.

门：`research/finiten/r2187_*.py`、`r2187b_*.py`、`r2187c_*.py`、`r2187d_*.py`、`r2187e_*.py`、`r2187f_*.py`；JSON `decycling_results/finiten/r2187*.json`；日志 `logs/r2187*.log`。KILL-GATE：不命中"顶点族拟阵化"（不用拟阵假设）、"BGT/Franz–Leone 插值用于森林"（本条用 1-定向 CSP，§2.6 判 VIABLE）、"两块鞍点 annealed 形态"（不用鞍点）；库外先例检索见 R2183-A（Mason/AHK），本条新增 Lorentzian 但非实根的结构定位。（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2187-A。主靶：证 whp $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（R2186-A）；并行 OPEN 路线为带定向权重生成函数 $W(z)=\sum_Aw(A)z^{\vert A\vert}$ 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 平衡（R2187-A(i)，局部因子 CSP 加分量可加定向熵）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2186-A 证 $\tau=k-e$ 与 $C^\ast$ 阈值、以 $31.34$ 倍超限否决 R2185 的 $(U)$ 侧 Lipschitz 链并把主靶修正为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（ER 门 $n\mathrm{Var}\le1.011$）；R2187-A 跳出已载入路线，引入 $W_k=\sum_Aw(A)$ 并证 $\log W_k=\log N_k+\log\mathbb E_{\mu_k}[w]$，$W_k$ 在 $2\,362$ 图上普遍 log-concave 且以定向熵二阶差分精确补偿 $N_k$ 的 $4$ 个 $K_{a,b}$ 失败（$4/4$），同时判死 $\det(I+zM)$、度乘积与 Euler 符号对合三类候选（$W(z)$ 全不实根）. $(L)$ 侧 Jensen 链严格，R2182/R2183/R2184 结论不变。'''

LINE_NEXT = r'''下一动作：① 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})\le C/n$ 的 concentration（$\pi_{\rm add}$ 的局部依赖与 Efron–Stein），直接交付 (VC) 与 $(U)$ 单点归约；② 证 $W_k$ 对所有图 log-concave（Lorentzian/注入）并给定向熵 $\frac1n\log\mathbb E_{\mu_k}[w]$ 的收敛 cluster expansion，以打通 R2187-A(i) 的平衡式；③ 用 R2182-A(iii) 的单序列夹逼给累计 slack 的上界；④ 把 bulk 抑制率 $e^{-0.425n}$（$c=3$）写成可证形态；⑤ 近侧三证书普适性与 3-连通核；⑥ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2187 弧审稿（增量，针对"跳出已载入路线"的要求）：本弧确实引入一个不依赖空腔、Kahn、Bethe 插值的新对象与精确恒等式，并给出判别性 no-go 群；档次为路线设计级增量，可复核性由 $2\,362$ 图精确整数门支撑，但**未推进到任何证明**. 硬伤：① $W_k$ log-concave 只是 $n\le16$ 的门，非定理，且"普遍"未被证明；② (i) 的"两侧转局部对象"仅为形式，定向熵在超临界 $\kappa_q$ 有巨分量，聚合物展开不一定收敛，§2.6 的畸变 $\sigma(c)$ 显式说明 $W$ 与 $Z$ 的率差 $\Theta(n)$，不得循环引用 Bethe；③ (ii) 的补偿律是恒等式 $\log W=\log N+\log\mathbb E w$ 的二阶差分重排，无额外不等式内容，其价值仅在于**指出 $W$ 才是 log-concave 的载体**；④ 实根性否定基于有限候选矩阵库（$10$ 个 $M$），不能排除其他局部可算 $M$；⑤ $W(-1)$ 非普遍为零，符号对合路线已判死，但 $(1+z)$ 重数分布可能与图结构相关，未解释；⑥ 本弧未给 $(U)$ 顶层与 $(L)$ 的 $\log N_K=o(n)$ 任何新上界，且未与主靶 $\mathrm{Var}(\pi_{\rm add})$ 建立联系，属并行而非合并. 升档路径：优先证 $W_k$ 的 Lorentzian 性（类比 AHK Mason(1)）与定向熵的收敛展开；若两者成立，(i) 的平衡式可用严格插值两半夹逼，并须同时给出 $\sigma(c)$ 畸变的显式补偿. 净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`，本弧为可执行的新路线登记而非解.

'''

QUEUE_TAIL = r'''⑤ M2 的 $(B)$ 侧（$d\ge6$）。'''


def replace_line(s, prefix, new, tag):
    lines = s.split('\n')
    hits = [i for i, l in enumerate(lines) if l.startswith(prefix)]
    assert len(hits) == 1, '%s hits=%d' % (tag, len(hits))
    lines[hits[0]] = new
    return '\n'.join(lines)


def replace_once(s, old, new, tag):
    assert s.count(old) == 1, '%s count=%d' % (tag, s.count(old))
    return s.replace(old, new, 1)


def main():
    cur = json.loads(io.open(FP, encoding='utf-8').read())
    s = io.open(P, encoding='utf-8', newline='').read()
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8')), \
        'doc changed by another writer; abort'
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2186
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2186-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十四次改写）',
                     '队首（2026-11-04 第二十五次改写）', 'queue tag')
    s = replace_once(s, QUEUE_TAIL,
                     QUEUE_TAIL + r'''⑥ 并行新路线：证 $W_k$ 的 Lorentzian 性与定向熵的收敛 cluster expansion 以打通 R2187-A(i) 的 $\log N_K=\log W_K-\log\mathbb E_{\mu_K}[w]$ 平衡。''',
                     'queue tail')

    a12 = '## 12 当前状态、依赖地图与下一步'
    assert s.count(a12) == 1
    s = s.replace(a12, REVIEW + a12, 1)

    rb = RBLOCK.strip('\n')
    dl = '+%d' % (rb.count('\n') + 1)
    db = '+%d' % len((rb + '\n').encode('utf-8'))
    assert s.count('@@DL@@') == 1 and s.count('@@DB@@') == 1
    s = s.replace('@@DL@@', dl, 1).replace('@@DB@@', db, 1)
    s = re.sub(r'本文统计：约 \d+ 行', '本文统计：约 %d 行' % s.count('\n'), s)

    assert s.count('|') == pipes0 and s.count('$') % 2 == 0
    assert '\r' not in s and '\t' not in s
    assert s.count('**R2187-A（') == 1 and s.count('最新 R = R2187-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R block (%s,%s) | pipes=%d dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('|'), chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
