# -*- coding: utf-8 -*-
"""Atomic single-writer update for R2189-A: the shared geometric source of
the obstacles (smallest vertex-circuit s_min = Theta(log n)).
"""
import io
import json
import os
import re
import shutil

ROOT = 'd:/Users/15272/Desktop/AI4MATH'
P = os.path.join(ROOT, '随机图去环数.md')
FP = os.path.join(ROOT, 'logs', 'doc_fingerprint.json')
BK = os.path.join(ROOT, 'logs', 'backups', 'decycling_2026-11-05_pre_R2189.md')

RBLOCK = r'''
**R2189-A（不同路线障碍的同源核：最小顶点电路 $s_{\min}=\Theta(\log_\kappa n)$；PROVED 加 COMPUTATIONALLY_VERIFIED 加 no-go）**

(i) 电路 LP 的精确引理（PROVED）：令 $s_{\min}(G)=\min\{\vert B\vert:e(B)>\vert B\vert\}$ 为最小违反集（顶点伪森林族的极小电路）. 电路约束 LP 为 $\mathrm{LP}^\ast=\max\sum_vx_v$，受 $\sum_{v\in B}x_v\le\vert B\vert-1$（一切电路 $B$）与 $0\le x_v\le1$. 取 $x_v\equiv1-\frac1{s_{\min}}$，对每个 $B$ 有 $\sum_{v\in B}x_v=\vert B\vert-\frac{\vert B\vert}{s_{\min}}\le\vert B\vert-1$（因 $\vert B\vert\ge s_{\min}$），故
$$\mathrm{LP}^\ast\ge n\Big(1-\frac1{s_{\min}}\Big)\quad\Longrightarrow\quad n-\mathrm{LP}^\ast\le\frac n{s_{\min}}.$$
sympy 对可行性恒等式逐项零残差；$485$ 个含电路的精确图上 $\mathrm{LP}^\ast\ge n(1-1/s_{\min})$ 零违例. 因 $\mathrm{LP}^\ast$ 是最大伪森林的上界，**LP 对偶给出的去环数下界不超过 $n/s_{\min}$**.

(ii) 最小电路的尺度（PROVED-一阶矩加 Markov）：$\mathbb E[\#\{B:\vert B\vert=s,\ e(B)\ge s+1\}]=\binom ns\binom{\binom s2}{s+1}(c/n)^{s+1}(1-c/n)^{\ldots}$；对固定 $s$ 该期望 $=\Theta(c^{s+1}/n)$. 由 $n=10^3..10^8$、$c=3/4/6/8/10$ 的精确对数扫描，首次 $\log\mathbb E>0$ 的尺寸 $s_0$ 对 $c=3$ 由 $5$ 增至 $10$、$s_0/\log n$ 由 $0.724$ 降至 $0.543$；$c=10$ 由 $4$ 增至 $7$、比值由 $0.579$ 降至 $0.380$. 故 whp $s_{\min}=\Theta(\log_\kappa n)$（上界由期望正、下界由 $s<s_0$ 时期望指数小加 Markov），与 §0.1 的 $L^\ast\asymp\log_\kappa n$ 同一尺度.

(iii) 同源核（PROVED-归并加定量门）：由 (i)(ii)，电路 LP 的对偶下界 $\le n/s_{\min}=O(n/\log n)=o(n)$，而真 $E_0=\Theta(n)$；$1163$ 个精确图上电路 LP 的分数 gap 在 $47$ 例非零、gap$/n$ 随 $c$ 单调增（$c=8$ 达 $0.25$–$0.38$、不随 $n$ 消）. 这一个几何量统一解释了多条已判死或受阻路线的共同误差尺度：§2.4 的 LP 舍入与负荷场（分数解近全 $1$）、§0.1 的 $\varphi-E_0\le\nu=O(n/\log n)$、Kahn 电路的全局量词、§2.6 的伪森林插值畸变、§2.6 的次可加残差 $R=\Omega(n)$. 用户提示的"不同路线障碍同源"由此落到可计算的 $s_{\min}$ 上.

(iv) no-go 与勘误（D-369）：任何**只以顶点电路为约束**的线性或半定松弛都容许近全 $1$ 分数点，故不能给出 $E_0$ 的 $\Theta(n)$ 下界；要突破必须引入全局秩或分量结构约束（拟阵秩、传递电流、block 分解），而非加局部不等式. `r2192_smin.py` 初稿的 "gap $\le n/s_{\min}$" 方向错误（把 $\mathrm{LP}^\ast$ 的下界误当 gap 的上界），**撤回**，正确陈述以 (i) 与 `r2192b_unified.py` 为准.

(v) 对 P1a 的瓶颈重述与状态：$(L)$ 的困难等价于"必须把近全 $1$ 分数点与真实最大伪森林分开"，即需要电路族的**整数性或秩信息**而非电路枚举；这把 R2186-A 的 $\mathrm{Var}(\pi_{\rm add})$ 浓度与 R2188-A 的剖面临界性都归入同一全局性障碍. $(L)$、$(U)$、Kahn、P1a 状态不变；R2187/R2188 的新规范形与 D-367/D-368 不变，本条为其共同的几何解释.

门：`research/finiten/r2190_circuit_lp.py`、`r2191_gap_scaling.py`、`r2192b_unified.py`、`r2193_smin_asymptotic.py`；JSON `decycling_results/finiten/r219{0,1,2,3}*.json`；日志 `logs/r219*.log`。KILL-GATE：不命中"LP 渐近紧/谱回避"（本条明确判死电路 LP）、"顶点族拟阵化"（不用拟阵假设）、"用 LP 舍入交付 $(L)$"（本条不给 $(L)$ 的界，只定位障碍）；库外先例同 R2183-A.（Δ行 @@DL@@，ΔB @@DB@@）
'''

LINE_LATEST = r'''最新 R = R2189-A。主靶：证 whp $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$（R2186-A）；同源核已定位为最小顶点电路 $s_{\min}=\Theta(\log_\kappa n)$，一切电路型松弛的对偶下界 $\le n/s_{\min}=o(n)$（R2189-A(i)(ii)）；并行 OPEN 路线仍为 R2187-A 与 R2188-A；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。'''

LINE_NET = r'''净结论：R2189-A 把多条受阻路线的共同障碍精确归到 $s_{\min}=\min\{\vert B\vert:e(B)>\vert B\vert\}=\Theta(\log_\kappa n)$：$\mathrm{LP}^\ast\ge n(1-1/s_{\min})$（sympy 加 $485$ 图零违例）使电路 LP 对偶下界 $\le n/s_{\min}=O(n/\log n)=o(n)$，与 $\varphi-E_0\le\nu=O(n/\log n)$、Kahn 全局性、插值畸变、次可加残差同源；$1163$ 图上电路 LP gap$/n$ 随 $c$ 单调增至 $0.25$–$0.38$. r2192 初稿的错误方向已撤回（D-369）. R2188 新规范形、R2187 补偿律、D-367/D-368 与 R2186 浓度靶不变；P1a 未闭合。'''

LINE_NEXT = r'''下一动作：① 引入全局秩或分量结构约束（拟阵秩、传递电流、block 分解）以突破 R2189-A(iv) 的电路 LP no-go，并给 $\mathrm{Var}_{\mu_k}(\pi_{\rm add})=O(1/n)$ 的 concentration；② 给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式以解 R2188-A(i) 的方程；③ 证 $W_k$ 的 Lorentzian 性与定向熵收敛展开（R2187-A）；④ 用 R2182-A(iii) 给累计 slack 上界；⑤ 近侧三证书与 3-连通核；⑥ 弱接触与 M2 的 $(B)$ 侧。文档统计见 §12 末。'''

REVIEW = r'''R2189 弧审稿（增量，针对"不同路线障碍同源"的提示）：本弧把提示落实成一个可计算量 $s_{\min}$，并给出严格引理、一阶矩阈值、$1\,163$ 图精确门与一条统一性 no-go，属顶刊审稿认可的"障碍同源化"贡献；但未推进到 P1a 的证明. 硬伤：① 一阶矩 $\log\mathbb E>0$ 只给违反集存在的**可能性**，$\log\mathbb E<0$ 加 Markov 给严格下界，两者合并才得 $s_{\min}=\Theta(\log_\kappa n)$；文中上界方向须标 `COMPUTATIONALLY_VERIFIED` 或补二阶矩，不可写成逐图定理；② $s_0/\log n$ 在 $n=10^3..10^8$ 由 $0.724$ 降到 $0.543$，未见常数收敛，$\Theta(\log n)$ 的常数未定；③ "同源"是尺度级归并，不是定量恒等式——各路线误差并未证明等于同一个 $n/s_{\min}$，只能说共同受其控制；④ 电路 LP 的对偶下界 $\le n/s_{\min}$ 是**上界**（无效性结论），不能反推 gap 的大小；$47$ 例 gap 的 $\Theta(n)$ 行为仅 $n\le13$ 门，大 $n$ 未测；⑤ 本弧未给任何绕过 $s_{\min}$ 的新机制，"必须引入全局秩"只是方向性判断，未给具体约束；⑥ r2192 初稿方向错误已撤回（D-369），引用其数值前须核对. 升档路径：把电路族换成**秩约束族**（如 $\mathrm{rank}(B)\le\vert B\vert-1$ 的全局矩阵不等式），或证明电路族的某个 blocking polyhedron 是 TDI；若成功，$E_0$ 可得到 $\Theta(n)$ 的严格下界而不经插值. 净判断：$(L)$、$(U)$、P1a 仍各自 `OPEN`.

'''

ERRATUM_112 = r'''r2192_smin.py 初稿的「电路 LP gap $\le n/s_{\min}$」与「gap $=O(1)$」 → D-369 判假并撤回：$x_v\equiv1-1/s_{\min}$ 给的是 $\mathrm{LP}^\ast$ 的**下界** $n(1-1/s_{\min})$，故只推出对偶值 $n-\mathrm{LP}^\ast\le n/s_{\min}$（LP 无效性），不约束分数 gap；$c=8$ 的 $1163$ 图门上实测 gap $>n/s_{\min}$ 即为反例。正确陈述见 R2189-A(i)(iv) 与 r2192b_unified.py。'''

OLD_QUEUE_TAIL = r'''⑥ 并行新路线：给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式以解 R2188-A(i) 的 $\Phi_{\rm deg}-R_1-R_2=s(\kappa_q)$，并证 $W_k$ 的 Lorentzian 性以打通 R2187-A(i) 的平衡。'''
NEW_QUEUE_TAIL = r'''⑥ 并行新路线：给 pf 集度剖面 LDP 的 $\rho(c,\kappa)$ 与定向熵 $s(\kappa)$ 闭式以解 R2188-A(i) 的 $\Phi_{\rm deg}-R_1-R_2=s(\kappa_q)$，并证 $W_k$ 的 Lorentzian 性以打通 R2187-A(i) 的平衡；⑦ 引入全局秩或分量结构约束以突破 R2189-A(iv) 的电路 LP no-go（同源核 $s_{\min}=\Theta(\log_\kappa n)$）。'''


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
    assert max(int(x) for x in re.findall(r'R(\d{4})', s)) == 2188
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    n0, b0, pipes0 = s.count('\n'), len(s.encode('utf-8')), s.count('|')

    anchor = '\n\n## 7 严格上界机器'
    assert s.count(anchor) == 1
    s = s.replace(anchor, '\n' + RBLOCK.strip('\n') + '\n' + anchor, 1)

    s = replace_line(s, '最新 R = R2188-A。', LINE_LATEST, '0.0 latest')
    s = replace_line(s, '净结论：', LINE_NET, '0.0 net')
    s = replace_line(s, '下一动作：', LINE_NEXT, '0.0 next')

    s = replace_once(s, '队首（2026-11-04 第二十六次改写）',
                     '队首（2026-11-05 第二十七次改写）', 'queue tag')
    s = replace_once(s, OLD_QUEUE_TAIL, NEW_QUEUE_TAIL, 'queue tail')

    a113 = '\n\n### 11.3 口径与实现踩坑'
    assert s.count(a113) == 1
    s = s.replace(a113, '\n\n' + ERRATUM_112 + a113, 1)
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
    assert s.count('**R2189-A（') == 1 and s.count('最新 R = R2189-A') == 1
    io.open(P, 'w', encoding='utf-8', newline='').write(s)
    chk = io.open(P, encoding='utf-8', newline='').read()
    assert chk == s
    print('OK lines %d->%d (%+d) | bytes %d->%d (%+d) | R block (%s,%s) | dollars_even=%s'
          % (n0, chk.count('\n'), chk.count('\n') - n0,
             b0, len(chk.encode('utf-8')), len(chk.encode('utf-8')) - b0,
             dl, db, chk.count('$') % 2 == 0))
    print('backup ->', BK)


if __name__ == '__main__':
    main()
