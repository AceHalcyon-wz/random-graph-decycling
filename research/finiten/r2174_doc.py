# -*- coding: utf-8 -*-
"""R2174 doc updater: append R2174-A, amend R2172-A criterion, add 11.2 line,
replace 0.0.  Single atomic write with fixed-point delta bookkeeping.
"""
import io, os, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BK = 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-03_pre_R2174.md'

R = r'''R2174-A（2-和类律的精确修正与 $T_{\rm c}$ 的界面位移转移公式；PROVED 加精确核验）

(i) 精确类律（PROVED）：设 $H=H_1\cup H_2$、$V(H_1)\cap V(H_2)=\{x,y\}$、$E_1\cap E_2=\varnothing$、三终端全在 $H_1$，记 $Z_2=Z(H_2)$、$X_2=R_{xy}(H_2)$，并定义界面位移向量
$$Y_P(H_1)=\sum_{F\subseteq E_1\ \text{森林},\ x\nsim y\ \text{于}\ F}t^{\vert F\vert}\,\mathbf 1\big[\mathrm{cl}(F\cup\{xy\})=P\big].$$
则逐类恒等
$$Z_P(H)=(Z_2-X_2)\,Z_P(H_1)+X_2\,Y_P(H_1).$$
证明两行：森林 $F\subseteq E$ 分裂为 $(F_1,F_2)$；$F_2$ 不连 $x,y$ 时 $\mathrm{cl}(F)=\mathrm{cl}(F_1)$ 且 $F_1$ 任意，$F_2$ 连 $x,y$ 时须 $F_1$ 不连 $x,y$ 且 $\mathrm{cl}(F)=\mathrm{cl}(F_1\cup\{xy\})$。

(ii) 与 R2131-A 的关系（PROVED）：$Y_P=(Z_P(H_1\oplus xy)-Z_P(H_1))/t$，$\oplus$ 为加一条平行边；故 $xy\notin E_1$ 时 $Y_P=(Z_P(H_1+xy)-Z_P(H_1))/t$，R2131-A 原样恢复。当 $xy\in E_1$ 时简单读法给 $0$ 而平行读法给 $Y_P\ne0$，这是 R2172-A 失配的结构原因。

(iii) $T_{\rm c}$ 转移公式（PROVED）：记 $v=(a,b,c,n,e)$ 为 $H_1$ 的五类计数、$s=Z_2-X_2$、$X=X_2$、$Q$ 为 $T_{\rm c}$ 的二次型、$\nabla Q$ 为其梯度、$\langle\cdot,\cdot\rangle$ 为对应双线性型，则
$$T_{\rm c}(H)=s^2\,T_{\rm c}(H_1)+sX\,\langle\nabla Q(v),Y\rangle+X^2\,Q(Y).$$
推论（纯比例转移的精确判据）：$T_{\rm c}(H)=s^2T_{\rm c}(H_1)$ 当且仅当 $\langle\nabla Q(v),Y\rangle=0$ 且 $Q(Y)=0$。两条件都是逐项多项式等式，可在固定 2-和上判定；该式同时给出 $T_{\rm c}\succeq0$ 跨 2-和的归纳接口，只需控制两个修正项。

(iv) 核验（COMPUTATIONALLY_VERIFIED，脚本 `research/finiten/r2174_twosum_law.py`）：四族——菱形按三角形 $012$ 分（$xy=01\in E_1$）、菱形按路径 $0$-$2$-$1$ 分（$xy=01\notin E_1$）、$C_4$（$xy=02$）、菱形加长 $3$ 耳——每族 $6$ 个有序三元组共 $24$ 例：五类恒等 $24/24$、$Y$ 等于平行增量 $24/24$、转移公式逐项零差 $24/24$、纯比例判据与实测逐例一致（中性恰 $12/24$）。新发现：$C_4$ 在 $xy\notin E_1$ 时纯比例转移仍失败（三元组 $(0,1,2)$ 与 $(2,1,0)$，界面对为 $\{0,2\}$），故 R2172-A 的"$c$-对 $\ne$ 界面对"只是菱形族的巧合判据，普适判据是 (iii) 的 $Q$-中性；菱形族的中性模式（$\{u,w\}\ne\{x,y\}$ 的 $8$ 例对 $\{u,w\}=\{x,y\}$ 的 $4$ 例）由 (iii) 解释而非独立条件。

与旧结论关系：R2131-A 在 $xy\notin E_1$ 时保持原样；R2172-A 的适用域判据被 (iii) 取代（其四型闭式与计数不变）；$T_{\rm c}\succeq0$ 的状态不变，本条只提供跨 2-和的归纳接口与修正项，不给符号。门：$24$ 例精确多项式核验（五类、$Y$、转移式三重断言）。（Δ行 $+DLO$，ΔB $+DBY$）'''

NEW00 = r'''最新 R = R2174-A。主靶：$(L)$ 的"顶层定位加全局极大一阶矩"（Kahn 只属 $(BL)$ 路线）；$(BL)$ 仍 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`。
净结论：$(L)$ 与 Kahn 量词分离，层和 Markov 界被确定性否证（R2173-A）；2-和类律补 $Y$ 项后逐类精确（R2174-A），$T_{\rm c}$ 有转移公式 $s^2T_{\rm c}(H_1)+sX\langle\nabla Q(v),Y\rangle+X^2Q(Y)$，纯比例转移 $\iff Q$-中性（$24/24$），R2172-A 的"$c$-对"判据被取代。
已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、2-和精确类律（R2174-A，含 $Y$ 项）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）、$K_4$ 闭式（R2170-A）、菱形四型（R2172-A）。
机检边界：CP $42\,124$ 例、DC $22\,886$ 例、因子 $2$ 界 $140\,808$ 值级加 $6\,876$ 系数级、割点因子化 $120/120$、五图因子 $288$ 例、2-和精确核验 $24/24$（R2174-A）、菱形四型 $24$ 例零违例；$T_{\rm c}$ 系数门 $10\,504+16\,610$；$Q_3$ 全部 $56$ 三元组 $5\,577\,260$ 单项；$\Delta\succeq0$ 穷举 $n\le6$（$514\,278$ 例）与 $n=7$ $2$-连通 $m\le9$（$3\,447\,780$ 例）。
下一动作：① $(L)$ 的 $H^{**}$ 退火率解析式与符号判定（先在 $K_4$ 链族定标）；② 弱接触的可证形态（$k_{\max}=\kappa_qn+o(n/\log n)$）；③ $(U)$ 斜率半边的两层耦合（$\#\{h>0\}$ 与 $\#\{h=0\}$ 同时被压）；④ 用 R2174-A 转移公式做 $2$-连通核的 $T_{\rm c}\succeq0$ 归纳（两修正项显号或成对相消）。文档统计见 §12 末。'''

OLD_R2172 = r'故 2-和律的可直接使用域须加条件"$c$-对 $\ne$ 界面对"；R2131-A 的已核域（$C_4$ 的 $24/24$）与本条不矛盾，但条文若不加此条件不可直接外推。'
NEW_R2172 = r'故 2-和律的可直接使用域须加条件"$c$-对 $\ne$ 界面对"；R2131-A 的已核域（$C_4$ 的 $24/24$）与本条不矛盾，但条文若不加此条件不可直接外推。【R2174-A 勘误：该判据只是菱形族的巧合；普适条件为 $T_{\rm c}$ 转移公式的 $Q$-中性，$Z_P$ 层律的普适条件是 $xy\notin E_1$，而 $C_4$ 在 $xy\notin E_1$ 时亦有两例非中性。】'

LINE112 = r'R2172-A 的"$c$-对 $\ne$ 界面对"判据 → 替代为 R2174-A 的 $Q$-中性判据（$C_4$ 在 $xy\notin E_1$ 时亦非中性 $2/6$；$Z_P$ 层律的普适条件为 $xy\notin E_1$）。'

ANCHOR6 = '\n## 6 严格下界机器\n'
A113 = '\n### 11.3 口径与实现踩坑（D 表精简）\n'


def main():
    assert os.path.exists(P)
    os.makedirs(os.path.dirname(BK), exist_ok=True)
    shutil.copy2(P, BK)
    s = io.open(P, encoding='utf-8', newline='').read()
    n0, b0 = s.count('\n'), len(s)
    assert s.count(ANCHOR6) == 1
    assert s.count(A113) == 1
    assert s.count(OLD_R2172) == 1, s.count(OLD_R2172)
    assert s.count('最新 R = ') == 1

    def assemble(dl, db):
        r = R.replace('DLO', dl).replace('DBY', db)
        out = s.replace(ANCHOR6, '\n' + r + '\n\n' + ANCHOR6, 1)
        i0 = out.find('最新 R = ')
        j0 = out.find('下一动作：', i0)
        k0 = out.find('\n', j0)
        out = out[:i0] + NEW00 + out[k0:]
        out = out.replace(OLD_R2172, NEW_R2172, 1)
        out = out.replace(A113, '\n' + LINE112 + '\n' + A113, 1)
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
    print('R2174 written: lines %d -> %d (d=%s), bytes %d -> %d (d=%s)'
          % (n0, o2.count('\n'), dl, b0, len(o2), db))
    print('pipes=%d dollars_even=%s' % (o2.count('|'), o2.count('$') % 2 == 0))


if __name__ == '__main__':
    main()
