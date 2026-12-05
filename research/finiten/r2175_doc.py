# -*- coding: utf-8 -*-
"""R2175 doc updater: append R2175-A, refine GAP-42 clause, replace 0.0."""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2175.md'

R = r'''R2175-A（P1a 计数侧的单序列 profile 重述、两条 no-go 与饱和模型路线；PROVED 等价链加 no-go）

(i) 恒等与三投影（PROVED）：记 $r_k=\frac{(k+1)N_{k+1}}{(n-k)N_k}$（均匀 $(A,v)$ 对上的可加概率）、$\pi_k=1-r_k$、$\Lambda_k=-\log\pi_k=-\log(1-r_k)$。则 $\bar g_k=(n-k)r_k$、$\bar g_k=(k+1)N_{k+1}/N_k$、$\log N_{k_{\max}}=\log\binom{n}{k_{\max}}-\sum_{k<k_{\max}}\Lambda_k$。故 $(L)$、斜率半边、顶层扩展度是同一序列 $(r_k)$ 的三个投影。

(ii) $(L)$ 的均值形态（PROVED-充分）：由 $-\log(1-r)\ge r$ 得 $\log N_{k_{\max}}\le nH(k_{\max}/n)-\sum_{k<k_{\max}}\Lambda_k\le nH(k_{\max}/n)-\sum_{k<k_{\max}}r_k$。因 $k_{\max}/n\in[1-u(c),1-\ell(c)]$ whp 且 $H$ 在该区间单调下降，
$$\sum_{k<k_{\max}}r_k\ \ge\ nH(1-u(c))-o(n)\ \Longrightarrow\ (L).$$
门槛：$H(1-u(c))$ 在 $c=3,4,6,10$ 为 $0.4063,0.5297,0.6459,0.6931$；经验值 $H(\kappa_q(3))=0.3956$。

(iii) 两条 no-go（PROVED）：(a) 线性松弛整族判死：$\sum r_k\le k_{\max}\approx0.5163n<0.6931n=H(1-u(10))n$，故 $c=10$ 时 (ii) 的前提不可能成立，$\log$ 权重不可去；(b) 退火 profile 数值远不足：$(L)$ 需 $\sum\Lambda_k=H(\kappa_q)n\approx0.3956n$（$c=3$），而 $\sum\Lambda^{\rm ann}_k=(H-A)n=0.13095n$，差约 $3$ 倍，即真实可加概率须比退火低 $e^{0.26n}$ 量级（与涨落间隙 $A(\kappa_q)=0.26446$ 同量级）。故 $(L)$ 不是一阶矩陈述，$\Lambda_k\ge\Lambda^{\rm ann}_k$ 型路线不足。

(iv) 斜率半边的点态形态（PROVED-等价）：$R_k=\log\frac{k+1}{(n-k)r_k}$，$R_k$ 单调给 $\max_{k<k_{\max}}R_k=R_{k_{\max}-1}$，故
$$\text{斜率半边}\iff r_{k_{\max}-1}\ge\frac{k_{\max}}{n-k_{\max}+1}e^{-\beta^*}\iff\bar g_{k_{\max}-1}\ge k_{\max}e^{-\beta^*}.$$
$c=3$ 右端 $\approx6.4e^{-\beta^*}$；与 (ii) 的均值门槛 $H(1-u)/\kappa_q\approx0.47$ 相比弱 $e^{\beta^*}$ 量级。

(v) 饱和模型与条件引理（PROVED-一行加 OPEN 路线）：若 $A$ 的所有分量皆单圈（$\tau(A)=\vert A\vert-\vert E(A)\vert=0$，R2147-A(ii)），则外部点 $v$ 的可加条件退化为 $d_A(v)\le1$，其 Poisson 极限给 $\pi^{\rm cap}(\mu)=e^{-\mu}(1+\mu)$、$\Lambda^{\rm cap}(\mu)=\mu-\log(1+\mu)$（$\mu=c\kappa$；与 $\Lambda^{\rm cap}-\Lambda^{\rm ann}=1+\log\frac{\mu}{1+\mu}$ 逐点一致）；$c=3$ 的平均 $\Lambda^{\rm cap}\approx1.32>0.457$，故饱和化足以供 $(L)$。一般情形有精确一行：$\mathbf 1[v\ \text{可加}]\le\mathbf 1[d_A(v)\le1]+\mathbf 1[v\in B(A)]$（$B(A)$ 为与 $A$ 的树分量相邻的外部顶点集），故
$$\pi_k\ \le\ \overline{\mathbb P}_k(d\le1)+\frac{\mathbb E\vert B(A)\vert}{n-k},$$
其中横线为对 $A\in\mathcal A_k$ 的平均。于是 $(L)$ 的充分条件收缩为一句可判定的结构断言：典型 $\mathcal A_k$ 的树分量亏量 $\tau(A)$ 与树边界 $\vert B(A)\vert$ 均为 $o(n)$，且平均 $d_A(v)$ 的 $t^1$-矩不超 Poisson 型。此路线仍 `OPEN`，但它是把 $(L)$ 从"计数塌缩"改写为"$\tau$ 与 $B$ 的 $o(n)$ 控制"的第一条显式入口。

(vi) 与旧结论关系：GAP-42 的 profile 律在本条落成 $(r_k)$ 序列的一条均值下界（(ii)，绑定）与一条顶层点态下界（(iv)，松 $e^{\beta^*}$）；$(L)$ 状态仍 `OPEN`，$(BL)$ 的 Kahn 定位不变。门：无新机检（门槛均为闭式计算，无随机读数）。（Δ行 $+DLO$，ΔB $+DBY$）'''

NEW00 = r'''最新 R = R2175-A。主靶：$(L)$ 的 profile 律（$\Lambda_k$ 逐层下界；均值式绑定、顶层点态松）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)` 但只属该路线。
净结论：$(L)$ 与 Kahn 量词分离、层和 Markov 界确定性否证（R2173-A）；2-和精确类律与 $T_{\rm c}$ 转移公式，纯比例转移 $\iff Q$-中性（R2174-A）；$(L)$ 与斜率半边是同一 $(r_k)$ 序列的两条不等式，无对数线性松弛对 $c=10$ 判空、退火 profile 差 $3$ 倍（R2175-A）。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$（R2174-A）；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）。
下一动作：① 树分量亏量 $\tau(A)$ 与树边界 $\vert B(A)\vert$ 的 $o(n)$ 判定（把 $\pi_k\le\pi^{\rm cap}_k+o(1)$ 变成 $(L)$）；② $H^{**}$ 退火率符号与 $K_4$ 链族定标；③ 弱接触 $k_{\max}=\kappa_qn+o(n/\log n)$ 的可证形态；④ 用 R2174-A 转移公式做 $2$-连通核的 $T_{\rm c}\succeq0$ 归纳。文档统计见 §12 末。'''

OLD42 = r'profile 律降为等价投影。'
NEW42 = r'R2175-A 进一步把两条残余都写成同一序列 $r_k$ 的显式不等式（均值式绑定、顶层点态松）。'

ANCHOR6 = '\n## 6 严格下界机器\n'


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    assert s.count(ANCHOR6) == 1
    assert s.count('最新 R = ') == 1
    assert s.count(OLD42) == 1, s.count(OLD42)

    def assemble(dl, db):
        r = R.replace('DLO', dl).replace('DBY', db)
        out = s.replace(ANCHOR6, '\n' + r + '\n\n' + ANCHOR6, 1)
        i0 = out.find('最新 R = ')
        j0 = out.find('下一动作：', i0)
        k0 = out.find('\n', j0)
        out = out[:i0] + NEW00 + out[k0:]
        out = out.replace(OLD42, NEW42, 1)
        return out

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
    print('R2175 written: lines %d -> %d (d=%s), bytes %d -> %d (d=%s)'
          % (n0, o2.count('\n'), dl, b0, len(o2), db))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
