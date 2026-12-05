# -*- coding: utf-8 -*-
"""Wrap-up round:
 1) relocate R2173-A / R2175-A / R2176-A from end of 5.18 (MTP theme) to end of 6.5
    (top-layer/profile theme, anchor before '## 7 严格上界机器') — topic-section rule;
 2) restore the '+' signs lost in the delta lines of R2173-A and R2175-A;
 3) append R2177-A (2-domination lemma) at the same new location;
 4) replace 0.0 (latest R = R2177-A);
 5) register D-365 (product-ansatz ban) in 11.3.
Single atomic write; report the whole-file delta of this round.
"""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2177.md'

M3 = 'R2173-A（$(L)$ 靶心重刻'
M5 = 'R2175-A（P1a 计数侧'
M6 = 'R2176-A（可加性判据'
D3 = '（Δ行 $22$，ΔB $3267$）'
D5 = '（Δ行 $21$，ΔB $2658$）'
D3F = '（Δ行 $+22$，ΔB $+3267$）'
D5F = '（Δ行 $+21$，ΔB $+2658$）'
D6 = '（Δ行 $+21$，ΔB $+2207$）'
A7 = '\n## 7 严格上界机器\n'
A114 = '\n### 11.4 错误案例（E 表）'

R7 = r'''R2177-A（最大伪森林的 2-支配必要条件与最小去环集的度剩余界；PROVED）

(i) 引理（PROVED，一行）：设 $G[A]$ 为伪森林且 $\vert A\vert=k_{\max}$，则每个 $v\notin A$ 满足 $d_A(v)\ge2$。证明：$d_A(v)\le1$ 时 $A+v$ 仍为伪森林（$d=0$ 平凡；$d=1$ 时唯一邻点落在树分量给 $t_S=1$、$d-t_S=0$，落在单圈分量给 $t_S=0$、$d-t_S=1$），与 $k_{\max}$ 的极大性矛盾。

(ii) 完全判据（PROVED，R2147-A(i) 的树分量语义版）：$A$ 全局极大 $\iff$ 对一切 $v\notin A$ 有 $d_A(v)\ge2$ 且 $t_S(v)\le d_A(v)-2$。

(iii) 推论（最小伪森林去环集的度剩余界，PROVED）：令 $S=V\setminus A$，则每个 $s\in S$ 在 $A$ 内至少有两个邻点，故
$$2e(S)=\sum_{s\in S}\deg(s)-e(S,A)\ \le\ \sum_{s\in S}\big(\deg(s)-2\big),\qquad\text{即}\quad e(S)\le\frac12\sum_{s\in S}\big(\deg(s)-2\big).$$
$c=3$ 时右端均值 $0.0674n$（$S$ 近独立），而 $\mathbb E[e(S)]=\binom{\vert S\vert}{2}c/n\approx0.027n$，故该约束真实但温和：它是"最小去环集必须几乎独立"的显式形式。

(iv) 算法限制（D-365）：把"全部 $v\notin A$ 被阻塞"当独立事件做乘积估计 $\prod_{v\notin A}(1-\pi(A))$ 是错的——阻塞事件强相关，乘积式会给出 $\mathbb E[N^{**}_{k_{\max}}]\approx e^{-0.14n}<1$ 的荒谬值。顶层计数的合法一阶矩起点是"给定 $A$ 时 $\{d_A(v)\ge2\}_{v\notin A}$ 条件独立（其边集互不相交）"，不得整体乘积化；此限制不否定 R2173-A(iii) 的 $N^{**}$ 一阶矩路线，但规定其唯一合法算法。

与旧结论关系：2-支配是 R2147-A(i) 的直接推论，本条把它提为独立引理并给出 $S$ 的度剩余界；$(L)$ 与 $(U)$ 状态不变。门：无新机检（引理为一行判定，推论为一次度数和）。（Δ行 $+DLO$，ΔB $+DBY$）'''

NEW00 = r'''最新 R = R2177-A。主靶：$(L)$ 的无圈占比定律（$\sum\Lambda_{\rm ref}(f(\kappa))=H(\kappa_q)n$；$c=3$ 需 $f\approx0.5$）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：$(L)$ 与 Kahn 量词分离（R2173-A）；2-和精确类律与 $T_{\rm c}$ 转移公式、纯比例转移 $\iff Q$-中性（R2174-A）；$(L)$ 与斜率半边是同一 $(r_k)$ 序列的两条不等式，退火欠冲、饱和过冲（R2175-A）；$(L)$ 锚到树分量顶点占比 $f$ 的插值定律，目标 $f^\ast\approx0.507$（R2176-A）；最大伪森林满足 2-支配且最小去环集有度剩余界，顶层一阶矩禁用乘积估计（R2177-A）。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$（R2174-A）、参考 profile 四组 $\mu$（R2176-A）；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）。
下一动作：① $f(\kappa)$ 的亏量与熵平衡律（$\tau(A)$ 与树分量尺寸分布；$c=3$ 目标 $f\approx0.5$）；② 2-支配加 $t_S\le d-2$ 的顶层计数（以条件独立为起点，D-365）；③ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$ 的可证形态；④ 用 R2174-A 转移公式做 $2$-连通核的 $T_{\rm c}\succeq0$ 归纳。文档统计见 §12 末。'''

D365 = r'''D-365（R2177-A）：顶层计数的"全部外部点被阻塞"不得做乘积估计 $\prod_{v\notin A}(1-\pi(A))$（阻塞事件强相关，该式给出 $\mathbb E[N^{**}_{k_{\max}}]\approx e^{-0.14n}<1$ 的荒谬值）；合法起点是"给定 $A$ 时 $\{d_A(v)\ge2\}_{v\notin A}$ 条件独立（边集不交）"。

'''


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    for m in (M3, M5, M6, D3, D5, D6, A7, A114):
        assert s.count(m) == 1, (m, s.count(m))
    i3, i5, i6 = s.find(M3), s.find(M5), s.find(M6)
    e3 = s.find(D3, i3) + len(D3)
    e5 = s.find(D5, i5) + len(D5)
    e6 = s.find(D6, i6) + len(D6)
    assert i3 < e3 < i5 < e5 < i6 < e6
    b2173 = s[i3:e3].replace(D3, D3F, 1)
    b2175 = s[i5:e5].replace(D5, D5F, 1)
    b2176 = s[i6:e6]
    # cut: from i-2 (the two blank-line newlines before the block) to e
    out = s[:i6 - 2] + s[e6:]
    out = out[:i5 - 2] + out[e5:]
    out = out[:i3 - 2] + out[e3:]
    # local blank-line cleanup between R2174 delta and '## 6'
    j4 = out.find('（Δ行 $+21$，ΔB $+2103$）')
    assert j4 > 0
    k6 = out.find('\n## 6 严格下界机器\n', j4)
    assert k6 > j4
    seg = out[j4:k6]
    seg = seg.replace('\n\n\n\n', '\n\n\n').replace('\n\n\n\n', '\n\n\n')
    out = out[:j4] + seg + out[k6:]
    ins = (b2173 + '\n\n\n' + b2175 + '\n\n\n' + b2176 + '\n\n\n' + R7 + '\n\n')
    out = out.replace(A7, '\n' + ins + A7, 1)
    i0 = out.find('最新 R = ')
    j0 = out.find('下一动作：', i0)
    k0 = out.find('\n', j0)
    out = out[:i0] + NEW00 + out[k0:]
    out = out.replace(A114, '\n' + D365 + A114, 1)

    def assemble(dl, db):
        return out.replace('DLO', dl).replace('DBY', db)

    dl, db = '0', '0'
    for _ in range(80):
        o = assemble(dl, db)
        d1, d2 = o.count('\n') - n0, len(o) - b0
        if str(d1) == dl and str(d2) == db:
            break
        dl, db = str(d1), str(d2)
    o = assemble(dl, db)
    assert o.count('\n') - n0 == int(dl)
    assert len(o) - b0 == int(db)
    assert o.count('|') == s.count('|'), (o.count('|'), s.count('|'))
    assert o.count('$') % 2 == 0
    assert o.count('\r') == 0 and o.count('\t') == 0
    assert 'R2173-A（$(L)$' in o and 'R2175-A（P1a' in o and 'R2176-A（可加性' in o
    assert o.find('R2173-A（$(L)$') > o.find('\n## 6 严格下界机器\n')
    assert o.find('R2177-A（') > o.find('\n## 6 严格下界机器\n')
    assert o.find('\n## 7 严格上界机器\n') > o.find('R2177-A（')
    io.open(P, 'w', encoding='utf-8', newline='').write(o)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == o
    print('wrap-up ok: lines %d -> %d (d=%s), bytes %d -> %d (d=%s)'
          % (n0, o2.count('\n'), dl, b0, len(o2), db))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
