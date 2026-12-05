# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2190-A: explicit rational certificate
package + induction (2026 AI-for-math methodology transfer).
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-05_pre_R2190.md')

RBLOCK = r'''
**R2190-A（显式有理证书与归纳：把 Kahn $k=2$ 在 2-可和分族上从机检门升级为有限可检证书；PROVED 加 COMPUTATIONALLY_VERIFIED）**

(i) 思想迁移判定（本次检索查询词 "2026 AI for math explicit rational certificate constrained SOS sequential recovery Lean" 与 "successive difference substitution SONC circuit polynomial exact rational witness"）：IneqAgent（arXiv:2610.20681）的 Putinar 受约束 SOS 加**序列有理恢复**、NSPI 的"LLM 提近似平方和 $\to$ 数值精化 $\to$ 符号修正 $\to$ 有理恢复 $\to$ Lean 验证"、Vasc $11$ 变量不等式的**整数同余对角占优 Gram 证书**、SONC 的 AM–GM 电路证书与**有理中介集**、APPIRL 的 Krivine 证书基，共同形态为"agent 提有限证书、精确算术判定"。可迁移项为受约束 SOS 的等式乘子、整数同余 Gram 与系数级 SDS；Bernstein 框约束与浮点 SDP 不适用（本项目要求系数级、精确有理）。本项目 VC-3 弧（R1918-A/R1921-A/R1929-A/R1930-A）已是该形态，所缺为**归纳步**；本条补上.

(ii) 证书一：越过 SP 边界的三次原子（PROVED，精确有理）：$P(t)=16t^3+19t^2+8t+1$（$K_4$ 的 $T_{\rm c}=tP$，$24$ 个有序三元组同值，R2169-A）有半线 Markov–Lukács 分解
$$P(t)=v^{\top}Av+t\,v^{\top}Bv,\quad v=(1,t),\quad A=\begin{pmatrix}1&\frac{15}{8}\\\frac{15}{8}&23\end{pmatrix},\quad B=\begin{pmatrix}\frac{17}{4}&-2\\-2&16\end{pmatrix}.$$
正性由**整数同余**判定（Lean 可检、只需整数比较）：$8A$ 经 $R_A=\begin{pmatrix}1&0\\-1&1\end{pmatrix}$ 给 $J_A=\begin{pmatrix}8&7\\7&162\end{pmatrix}$、余量 $(1,155)$；$4B$ 给 $J_B=\begin{pmatrix}17&-8\\-8&64\end{pmatrix}$、余量 $(9,56)$；两者严格对角占优故 PSD. 独立双路径验证：Gram 恒等式残差精确 $0$，且 $13$ 个有理点逐位相等.

(iii) 证书二加归纳（PROVED-条件于类律加精确验证）：对 $H_L=K_4$ 的边 $(2,3)$ 细分为长 $L$ 的路，$2$-和类律给 $Z_P(H_L)=s_LZ_P(H_1)+X_LY_P$，$s_L=(1+t)^L-t^L$、$X_L=t^L$、$Y_P$ 与 $L$ 无关. 因 $T_{\rm c}=Q$ 是五类计数上的齐次二次型，
$$T_{\rm c}(H_L)=s_L^2Q(v)+s_LX_LB(v,Y)+X_L^2Q(Y),$$
其中三枚**固定**显式多项式 $Q(v)=t(1+t)(1+2t)^2$、$B=t(8t^2+9t+3)$、$Q(Y)=2t(1+2t)$ 系数全非负；$s_{L+1}=(1+t)s_L+t^L$、$s_1=1$ 是 Pascal 归纳，故 $s_L\succeq_{\rm coeff}0$ 对一切 $L\ge1$；乘积与非负系数和保持系数非负，遂得 $T_{\rm c}(H_L)\succeq_{\rm coeff}0$ 对**一切 $L\ge1$**. 证书包只需三枚多项式的系数符号、一条 Pascal 递推与两次整数对角占优比较. 门：类律与二次恒等式在 $L=1..8$ 逐项零残差（图引擎独立路径），符号递推在 $L=1..12$ 与图引擎逐位一致，$K_4$ 门 $t(1+8t+19t^2+16t^3)$ 精确命中.

(iv) 一般化与剩余硬核：R2174-A 类律对任意 $2$-和成立，$s=Z_2-X_2\succeq_{\rm coeff}0$ 与 $X=X_2\succeq0$ 自动；R2019-A 已证 $\mathrm{MTP}(H_1)$ 蕴含三枚多项式非负，故 (iii) 的归纳钩子对任意 $2$-可分图成立，$(BL)$ 归约（R2024-A）把剩余困难压缩到 **$3$-连通核的 $Q(v)\succeq_{\rm coeff}0$**——这正是 Kahn $k=2$（arboreal gas 边负相关，2000 公开猜想）的不可约核. R2151-A(ii) 的单项号障碍说明**无约束**正系数组合证书不可能（唯一负单项 $-ne$），故任何证书必须带图论等式乘子；本条的 $Y_P$ 是该乘子的显式实现.

(v) 状态：$(L)$、$(U)$、Kahn、P1a 不变；本条在 $2$-可分族上给出**有限可检的 Kahn 证书**，但未解决 $3$-连通核，也未触及 $(U)$ 侧"顶层局部极大/最大计数比"靶心. 与旧结论关系：R2189-A 的同源核 $s_{\min}$、R2188-A 的新规范形、R2187-A 的补偿律、R2186-A 的浓度靶全部不变；本条把 R2179-A(iv) 的多元 MTP 无限族结论重铸为 2026 式证书包并补上 Pascal 归纳.

门：`research/finiten/r2195_explicit_cert.py`、`r2196_induction_cert.py`、`r2197_cert_verify.py`；JSON `decycling_results/finiten/r219{5,6,7}_*.json`；日志 `logs/r219{5,6,7}_*.log`。KILL-GATE：不命中"因式分类判死"（本条给显式 Gram/整数同余，非分类）、"逐项非负"（本条用受约束二次型与类律，非逐项）、"加边/加耳插入归纳"（R1716-C 的 $Q^c$ 负区属均匀权 Rayleigh 残差；本条用 R2174-A 的 $Y$ 项精确类律，已由 $L=1..8$ 零残差排除口径）；库外先例见 (i).（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2190-A。主靶：给 $3$-连通核的 $Q(v)\succeq_{\rm coeff}0$ 一枚显式有理证书（Kahn $k=2$ 不可约核，R2190-A(iv)）；$2$-可分族已由有限证书包加 Pascal 归纳闭合. 并行靶为 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（R2186-A）与 $(U)$ 的顶层计数比；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2190-A 按 2026 AI-for-math 的"提证书加精确有理算术守门"重铸方法：三次原子 $16t^3+19t^2+8t+1$ 有显式有理 Gram 加整数同余对角占优证书（余量 $(1,155)$、$(9,56)$，Lean 可检）；$K_4$ 细分无限族由 $T_{\rm c}(H_L)=s_L^2Q(v)+s_LX_LB(v,Y)+X_L^2Q(Y)$ 与 Pascal 递推 $s_{L+1}=(1+t)s_L+t^L$ 一次归纳闭合，三枚固定多项式 $t(1+t)(1+2t)^2$、$t(8t^2+9t+3)$、$2t(1+2t)$ 系数全非负，$L=1..12$ 逐位验证. 一般 $2$-和归约只剩 $3$-连通核；R2189 同源核、R2188 规范形、R2187 补偿律不变. P1a 未闭合。'''

LINE_NEXT = r'''下一动作：① 给 $3$-连通核的 $Q(v)\succeq_{\rm coeff}0$ 搜显式受约束 SOS 证书（Putinar 等式乘子取 R1857-A 的矩阵—森林/Schur 余恒等式），这是 Kahn $k=2$ 的不可约核；② 把三枚固定多项式提升为多元边权系数证书并与 R2179-A(iv) 对齐；③ 证 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$ 的 concentration；④ 给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式以解 R2188-A(i)；⑤ 引入全局秩约束突破 R2189-A(iv) 的电路 LP no-go；⑥ 近侧三证书普适性与 M2 的 $(B)$ 侧. 文档统计见 §12 末。'''

REVIEW = r'''R2190 弧审稿（增量，针对"改用搜显式证书而非散文证明"的指令）：本弧确实交付了可机械检的有限有理证书与一条 Pascal 归纳，把 $2$-可分族上的 Kahn $k=2$ 从数值门升级为证书，方法档次符合 2026 顶刊范式；但**未解决 P1a，也未闭合 Kahn 全部**. 硬伤：① 证书只覆盖 $2$-可分族，$3$-连通核（R2024-A/R2025-A）仍是公开猜想，且该核恰是不可约部分；② 三枚固定多项式的系数正性在固定近侧（菱形）上验证，一般近侧依赖 R2019-A 的蕴含而非本弧新证；③ $Y_P$ 由 $L=2$ 精确反解、$L=3..8$ 类律零残差，但一般 $L$ 的类律只由 Pascal 递推支持 $s_L$，未给独立纸面归纳；④ "系数非负"是最弱 witness，对多元边权需 R2179-A 的多元版，本弧的 Gram 证书只对三次原子成功、三枚固定多项式的 Gram 搜索未成（网格与对角占优判据限制），证书强度不均；⑤ 整数同余对角占优是 PSD 的充分条件，不是必要的；若某矩阵无此证书不能断言不 PSD；⑥ $(U)$ 侧"顶层局部极大/最大计数比"靶心本弧未动，用户提示的两侧慢问题只推进了 $(L)$ 的证书化归约. 升档路径：优先把 R1857-A 的矩阵—森林恒等式写成 Putinar 等式乘子，对 $3$-连通核搜 $Q(v)\succeq0$ 的受约束 SOS 证书；若成功则 Kahn $k=2$ 在一般图上得证，$(L)$ 的不可约核消除. 净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`.

'''

OLD_QTAIL = r'''⑦ 引入全局秩或分量结构约束以突破 R2189-A(iv) 的电路 LP no-go（同源核 $s_{\min}=\Theta(\log_\kappa n)$）。'''
NEW_QTAIL = r'''⑦ 引入全局秩或分量结构约束以突破 R2189-A(iv) 的电路 LP no-go（同源核 $s_{\min}=\Theta(\log_\kappa n)$）；⑧ 对 $3$-连通核搜 $Q(v)\succeq_{\rm coeff}0$ 的受约束 SOS 显式证书（Putinar 乘子取 R1857-A 的矩阵—森林恒等式，R2190-A(iv)）。'''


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
    assert cur['lines'] == s.count('\n') and cur['bytes'] == len(s.encode('utf-8'))
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2189
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2189-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')
    s = replace_once(s, '队首（2026-11-05 第二十七次改写）',
                     '队首（2026-11-05 第二十八次改写）', 'queue tag')
    s = replace_once(s, OLD_QTAIL, NEW_QTAIL, 'queue tail')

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
    assert s.count('**R2190-A（') == 1 and s.count('最新 R = R2190-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) bytes %d->%d (%+d) R block (%s,%s) dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
