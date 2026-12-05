# -*- coding: utf-8 -*-
"""R2176 doc updater: append R2176-A, replace 0.0."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2176.md'

R = r'''R2176-A（可加性判据的树分量语义、参考插值 profile 与 $(L)$ 的无圈占比形态；PROVED 加 COMPUTATIONALLY_VERIFIED 表）

(i) 精确判据的树分量语义（PROVED，改写 R2147-A(i)）：设 $A$ 伪森林、$v\notin A$、$d=\deg_A(v)$、$t_S(v)=v$ 的 $A$-邻点所触及的不同树分量个数，则 $A+v\in\mathcal A_{k+1}\iff d-t_S\le1$；等价读法是 $t_S(v)\ge d-1$。于是
$$\pi(A)=\mathbb P_v\big(t_S(v)\ge d-1\big),$$
即"$d$ 个邻点几乎都落在互不相同的树分量里"。两端：$\tau(A)=0$（全单圈）时 $\pi(A)=\mathbb P(d\le1)$；$f(A)=1$（全树，且树分量数远大于 $d$）时 $\pi(A)\approx1$。

(ii) 参考插值 profile（PROVED-单调性加门表）：取 $d\sim\mathrm{Poisson}(\mu)$（$\mu=c\kappa$）、每个邻点以概率 $f$ 落在互不相同的树分量，定义
$$\pi_{\rm ref}(f;\mu)=\sum_{j\ge0}w_j(\mu)\,c_j(f),\qquad w_j=\frac{\mu^je^{-\mu}}{j!},\quad c_0=c_1=1,\quad c_j(f)=j f^{j-1}(1-f)+f^j\ (j\ge2).$$
端点 $\pi_{\rm ref}(0)=e^{-\mu}(1+\mu)$、$\pi_{\rm ref}(1)=1$；$c_j'(f)=j(j-1)f^{j-2}(1-f)\ge0$，故 $\Lambda_{\rm ref}=-\log\pi_{\rm ref}$ 关于 $f$ 严格下降，$\Lambda_{\rm ref}(0)=\mu-\log(1+\mu)$、$\Lambda_{\rm ref}(1)=0$。

(iii) 数值锚（COMPUTATIONALLY_VERIFIED；`research/finiten/r2176_refprofile.py`，精确有理加高精度，Poisson 截断 $J=14$）：$\mu=2.6$（$c=3$、$\kappa_q=0.8652$）时 $\Lambda_{\rm ref}(0)=1.3191$、$\Lambda_{\rm ref}(0.5)=0.4671$、$\Lambda_{\rm ref}(1)=0$；目标均值 $0.457$（R2175-A(ii)）对应 $f^\ast=0.5069$。$\mu=2.1$：$f^\ast=0.3895$；$\mu=3.0$：$f^\ast=0.5726$。

(iv) $(L)$ 的无圈占比形态（PROVED-归约加 OPEN 定律）：$(L)$ 等价于 $\sum_{k<k_{\max}}\Lambda_k=H(\kappa_q)n-o(n)$。以 $\Lambda_{\rm ref}(f)$ 作参照，$f=0$ 端给 $\sum\Lambda=0.654n$（过冲，R2175-A 已判不可能），$f=1$ 端给 $0$（欠冲，则 $N_{k_{\max}}=e^{H(\kappa_q)n+o(n)}$，与 $(L)$ 相反）。故 $(L)$ 归结为单一定律
$$\sum_{k<k_{\max}}\Lambda_{\rm ref}\big(f(\kappa);c\kappa\big)=H(\kappa_q)n-o(n),\qquad f(\kappa)=\text{典型 }\mathcal A_{\kappa n}\text{ 中落在树分量的顶点占比};$$
$c=3$ 时该定律给 $f(\kappa_q)\approx0.51$，即"典型最大伪森林约一半顶点在树分量里"。这是 $(L)$ 的第一个以图结构量（$\tau(A)$ 与树分量尺寸分布）为未知的定量形态。

(v) 状态与机制：`OPEN`。$f$ 由"饱和化成本"（每多一条边乘以 $c/n$）与"树分量熵收益"（每个树分量贡献 $(s-1)$ 条边的缺口）的平衡决定，等价于 $\tau(A)$ 与树分量尺寸分布的联合定律；$(U)$ 与 $(L)$ 的其余状态不变。

与旧结论关系：把 R2175-A 的 profile 律锚到 $f$ 这一可测结构量上；两端模型（cap 与全树）分别对应已判的过冲与欠冲，故 $f$ 必须取中间值——这是"退火—饱和"两模型之间真正的插值参数。门：参考 profile 的精确多项式与四组 $\mu$ 的表（脚本 `r2176_refprofile.py`）；单调性与端点为纸面（$c_j$ 的导数非负）。（Δ行 $+DLO$，ΔB $+DBY$）'''

NEW00 = r'''最新 R = R2176-A。主靶：$(L)$ 的无圈占比定律（$\sum\Lambda_{\rm ref}(f(\kappa))=H(\kappa_q)n$；$c=3$ 需 $f\approx0.5$）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：$(L)$ 与 Kahn 量词分离、层和 Markov 界确定性否证（R2173-A）；2-和精确类律与 $T_{\rm c}$ 转移公式（R2174-A）；$(L)$ 与斜率半边是同一 $(r_k)$ 序列的两条不等式，退火 profile 差 $3$ 倍、饱和端过冲（R2175-A）；$(L)$ 最终锚到"树分量顶点占比 $f$"的插值定律，$f=0$ 过冲 $0.654n$、$f=1$ 欠冲 $0$、目标 $0.457$ 给 $f^\ast\approx0.507$（R2176-A）。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$（R2174-A）、参考 profile 四组 $\mu$（R2176-A）；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）。
下一动作：① $f(\kappa)$ 的亏量—熵平衡律（$\tau(A)$ 与树分量尺寸分布；$c=3$ 目标 $f\approx0.5$）；② $H^{**}$ 退火率与 $K_4$ 链族定标；③ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$ 的可证形态；④ 用 R2174-A 转移公式做 $2$-连通核的 $T_{\rm c}\succeq0$ 归纳。文档统计见 §12 末。'''

ANCHOR6 = '\n## 6 严格下界机器\n'


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    assert s.count(ANCHOR6) == 1
    assert s.count('最新 R = ') == 1

    def assemble(dl, db):
        r = R.replace('DLO', dl).replace('DBY', db)
        out = s.replace(ANCHOR6, '\n' + r + '\n\n' + ANCHOR6, 1)
        i0 = out.find('最新 R = ')
        j0 = out.find('下一动作：', i0)
        k0 = out.find('\n', j0)
        return out[:i0] + NEW00 + out[k0:]

    dl, db = '0', '0'
    for _ in range(80):
        out = assemble(dl, db)
        d1, d2 = out.count('\n') - n0, len(out) - b0
        if str(d1) == dl and str(d2) == db:
            break
        dl, db = str(d1), str(d2)
    out = assemble(dl, db)
    assert out.count('\n') - n0 == int(dl)
    assert len(out) - b0 == int(db)
    assert out.count('|') == s.count('|')
    assert out.count('$') % 2 == 0
    assert out.count('\r') == 0 and out.count('\t') == 0
    io.open(P, 'w', encoding='utf-8', newline='').write(out)
    o2 = io.open(P, encoding='utf-8', newline='').read()
    assert o2 == out
    print('R2176 written: lines %d -> %d (d=%s), bytes %d -> %d (d=%s)'
          % (n0, o2.count('\n'), dl, b0, len(o2), db))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
