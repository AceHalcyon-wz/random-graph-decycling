# -*- coding: utf-8 -*-
"""R2173 doc updater: append R2173-A, replace 0.0, append 11.6 review,
amend 12.1 phrase, amend GAP-42, refresh 12.10 line-count.  Single atomic write.
"""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2173.md'

R = r'''R2173-A（$(L)$ 靶心重刻：与 Kahn 的量词分离、层和 Markov 界的确定性 no-go 与计数路线的最小充分条件；PROVED 加 no-go）

(i) 量词分离：R2167-A 已把 $T_{\rm c}\succeq0$ 的系数级重述定名为 Kahn–Winkler 边负相关，$(BL)$ 路线以该重述为核。但 $(L)$ 是单一系综 $\mathbb G(n,c/n)$ 上关于层 $k_{\max}$ 的 whp 陈述，Kahn 是全图逐系数陈述；$(BL)\Rightarrow(L)$ 为单向，逆向无已知形式蕴含（标 `OPEN`）。故"$(L)$ 的不可约核 $=$ Kahn"只成立于 $(BL)$ 路线；$(L)$ 本身仍是可绕开 Kahn 的独立靶。本条不改 $(L)$ 的 `OPEN` 状态，只修正靶心归属。

(ii) 层和 no-go（PROVED，确定性，对一切实现成立）：1-定向性对子集遗传，故任取一最大伪森林 $A_0$ 有 $N_{k_{\max}-j}\ge\binom{k_{\max}}{j}$（$1\le j\le k_{\max}$）；取 $j=\delta n$、$\kappa=k_{\max}/n$ 得
$$N_{k_{\max}-\delta n}\ \ge\ \binom{k_{\max}}{\delta n}\ =\ e^{\kappa n\,h(\delta/\kappa)(1+o(1))}.$$
于是任何"层和加 Markov"界 $N_{k_{\max}}\le\sum_{k\in W}\mathbb E[N_k]$（$W\supseteq\{k_{\max}\}$）若 $W$ 含距离 $\delta n$ 的层，其右端 $\ge e^{\kappa nh(\delta/\kappa)}$，只能证 $P(N_{k_{\max}}\ge t)\le e^{\kappa nh(\delta/\kappa)}/t$，对 $t=e^{\varepsilon n}$ 与 $\varepsilon<\kappa h(\delta/\kappa)$ 失效。故层和路线对 $(L)$（要求一切 $\varepsilon>0$）恒为空洞，必须把窗压到 $k_{\max}$ 的 $o(n)$ 邻域，或改用带线性熵代价的非局部过滤。

(iii) 计数路线的最小充分条件（PROVED-条件）：令 $N^{**}_k=\#\{A\in\mathcal A_k:\ A\ \text{全局极大}\}$，即不存在非空 $R\subseteq V\setminus A$ 使 $A\cup R$ 仍 1-定向。$k_{\max}$-集必全局极大，故 $N_{k_{\max}}\le\sum_kN^{**}_k$，从而
$$\sum_k\mathbb E[N^{**}_k]=e^{o(n)}\ \Longrightarrow\ (L).$$
这一条不依赖 Kahn，也不依赖接触；其内容是"1-定向加全局极大"的退火率 $H^{**}(\kappa)\le0$ 逐层成立。反向不成立：$K_4$ 链族（R1758）上 $N_{k_{\max}}$ 指数多，故该族必须 $H^{**}>0$，这给出 $H^{**}$ 判据的判别性实例。两条同源但更弱的充分条件：$(\alpha)$ 唯一性——若存在 $A_0$ 使一切最大伪森林满足 $\vert A\Delta A_0\vert=o(n)$，则 $N_{k_{\max}}\le\sum_{j=0}^{o(n)}\binom nj=e^{o(n)}$；$(\beta)$ 重配直径——在 $\mathcal A_{k_{\max}}$ 上以"单点交换、双方仍 1-定向且保大小"连边，若直径 $d=o(n/\log n)$ 则 $N_{k_{\max}}\le(n^2)^d=e^{o(n)}$。

(iv) $(U)$ 斜率半边的精确两层形态：由 $\sum_{A\in\mathcal A_{k_{\max}-1}}g(A)=k_{\max}N_{k_{\max}}$ 得
$$\frac{N_{k_{\max}-1}}{N_{k_{\max}}}=\frac{k_{\max}}{\bar g_{k_{\max}-1}},\qquad N_{k_{\max}-1}\le k_{\max}N_{k_{\max}}+\#\{A\in\mathcal A_{k_{\max}-1}:h(A)=0\}.$$
故斜率半边（$N_{k_{\max}-1}\le e^{\beta^*}N_{k_{\max}}$）等价于 $\bar g_{k_{\max}-1}\ge k_{\max}e^{-\beta^*}$；且当 $n>e^{\beta^*}/\kappa_q$ 时 $k_{\max}>e^{\beta^*}$，故它不能由"孤立极大计数"单独承担，必须同时证 $\#\{h>0\}$ 与 $\#\{h=0\}$ 都被 $e^{\beta^*}N_{k_{\max}}$ 压住。$(U)$ 仍 `OPEN`。

与旧结论关系：R2166–R2168 的"$(BL)$ 核 $=$ Kahn"保留但限定于 $(BL)$ 路线；$(L)$ 的计数路线靶心据此重刻为 (iii) 的 $H^{**}$ 符号或弱接触（$k_{\max}=\kappa_qn+o(n/\log n)$），GAP-42 的"profile 律"改为这两条之一。门：无新机检；本条全为纸面（(ii) 为确定性组合不等式加 Markov，(iii)/(iv) 为恒等式与显式界）。（Δ行 $+DELTA_LINES$，ΔB $+DELTA_BYTES$）'''

NEW00 = r'''最新 R = R2173-A。主靶：$(L)$ 的"顶层定位加全局极大一阶矩"（靶心重刻，Kahn 只属 $(BL)$ 路线）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`。
净结论：$(L)$ 与 Kahn 量词分离；层和 Markov 界被确定性否证（$N_{k_{\max}-\delta n}\ge\binom{k_{\max}}{\delta n}=e^{\Theta(n)}$）；计数路线收缩为 $\sum_k\mathbb E[N^{**}_k]=e^{o(n)}$，另备唯一性与重配直径两条免 Kahn 措施；$(U)$ 斜率半边精确化为 $\bar g_{k_{\max}-1}\ge k_{\max}e^{-\beta^*}$。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A，需 $c$-对条件）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、轨道门五图、菱形四型 $24$ 例零违例；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）。
下一动作：① $(L)$ 的 $H^{**}$ 退火率解析式与符号判定（先在 $K_4$ 链族上定标）；② 弱接触的可证形态（$k_{\max}=\kappa_qn+o(n/\log n)$）；③ $(U)$ 斜率半边的两层耦合（$\#\{h>0\}$ 与 $\#\{h=0\}$ 同时被压）；④ 修正 2-和类律（补 $Y$ 项，取代 R2172-A 的"$c$-对"判据）。文档统计见 §12 末。'''

REVIEW = r'''R2173 弧审稿（增量）：把 $(L)$ 的靶心从 Kahn 改判为"顶层定位加全局极大一阶矩"，并给出层和 Markov 界的第一条确定性 no-go（$N_{k_{\max}-\delta n}\ge\binom{k_{\max}}{\delta n}$ 对一切实现成立，故任何含 $\delta n$ 深层的层和界在 $\varepsilon\ll\kappa h(\delta/\kappa)$ 处失效）。净判断：这是 $(L)$ 侧自 R2166 以来第一次把"该路线不可能"形式化，方向正确。硬伤：(a) $(L)\Rightarrow$ Kahn 未证，量词分离只否定"等价"，不是分离定理；(b) $\sum_k\mathbb E[N^{**}_k]=e^{o(n)}$ 只是充分条件，$H^{**}$ 是含非局部约束的一阶矩，暂无纸面可算形态；(c) 唯一性与重配直径两条在 ER 上均未独立验证，且 $\vert A\Delta A_0\vert=o(n)$ 是几何陈述、与 R2148-A 的计数针尖读数不同型。升档路径：在 $K_4$ 链族（R1758/R1761）上先把 $H^{**}$ 的符号定标（该族 $N_{k_{\max}}$ 指数多，故必须 $H^{**}>0$），再判"全局极大"约束是否真能压住层熵。

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
A12 = '\n## 12 当前状态'
OLD121 = r'的不可约核是 Kahn $k=2$（一般图 arboreal gas 边负相关，全 $t$ 公开）'
NEW121 = r'的 $(BL)$ 路线核是 Kahn $k=2$（一般图 arboreal gas 边负相关，全 $t$ 公开），$(L)$ 本身的靶心重刻见 R2173-A'
OLD42 = r'GAP-42：$(L)$ 的精确算术内容：逐层可加性加 profile 律（剩余唯一输入为 profile 律）。'
NEW42 = r'GAP-42：$(L)$ 的精确算术内容：逐层可加性加 profile 律；R2173-A 后剩余输入改为"全局极大一阶矩 $\sum_k\mathbb E[N^{**}_k]=e^{o(n)}$"或"弱接触加层窗 $o(n)$"二者之一，profile 律降为等价投影。'
OLDST = r'本文统计：约 2180 行'
NEWST = r'本文统计：约 2300 行'


def assemble(Ls, Bs):
    r = R.replace('DELTA_LINES', Ls).replace('DELTA_BYTES', Bs)
    out = s.replace(ANCHOR6, '\n' + r + '\n\n' + ANCHOR6, 1)
    i0 = out.find('最新 R = ')
    assert i0 > 0
    j0 = out.find('下一动作：', i0)
    assert j0 > i0
    k0 = out.find('\n', j0)
    assert k0 > j0
    out = out[:i0] + NEW00 + out[k0:]
    out = out.replace(A12, '\n' + REVIEW + A12, 1)
    out = out.replace(OLD121, NEW121, 1)
    out = out.replace(OLD42, NEW42, 1)
    out = out.replace(OLDST, NEWST, 1)
    return out


def main():
    global s
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    assert s.count('最新 R = ') == 1
    assert s.count(ANCHOR6) == 1
    assert s.count(A12) == 1
    assert s.count(OLD121) == 1, s.count(OLD121)
    assert s.count(OLD42) == 1, s.count(OLD42)
    assert s.count(OLDST) == 1, s.count(OLDST)
    Ls, Bs = '0', '0'
    for _ in range(80):
        out = assemble(Ls, Bs)
        dl, db = out.count('\n') - n0, len(out) - b0
        if str(dl) == Ls and str(db) == Bs:
            break
        Ls, Bs = str(dl), str(db)
    out = assemble(Ls, Bs)
    assert out.count('\n') - n0 == int(Ls)
    assert len(out) - b0 == int(Bs)
    assert out.count('|') == s.count('|'), (out.count('|'), s.count('|'))
    assert out.count('$') % 2 == 0
    assert out.count('\r') == 0 and out.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(out)
    out2 = io.open(P, encoding='utf-8', newline='').read()
    assert out2 == out
    print('R2173 written: lines %d -> %d (d=%s), bytes %d -> %d (d=%s)'
          % (n0, out2.count('\n'), Ls, b0, len(out2), Bs))
    print('pipes=%d dollars_even=%s lines=%d' % (out2.count('|'), out2.count('$') % 2 == 0, out2.count('\n')))


if __name__ == '__main__':
    main()
