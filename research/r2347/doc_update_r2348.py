# -*- coding: utf-8 -*-
"""Atomic in-place update for R2348-A (second loop iteration)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups',
                   'backup_R2348_随机图去环数.md')

R_BLOCK = r"""
**R2348-A（$(U)$ 侧单环插值载体的精确谱相界、逐图 Bethe 上界的精确有理反例与临界简并；有限反例 `PROVED`，机制定标 `HEURISTIC`）**：(i) 圈 $C_n$ 上的 1-定向 site–bond 模型（每点删除或保留、每条边由左端占用、右端占用或不占用，权 $\lambda^{\vert A\vert}$）有四态转移矩阵 $T=\begin{pmatrix}1&\lambda&0&0\\1&0&\lambda&\lambda\\1&0&\lambda&\lambda\\1&0&0&\lambda\end{pmatrix}$，$\tilde Z_{C_n}=\mathrm{tr}(T^n)$；特征多项式精确为 $p(z)=z\big[z^3-(2\lambda+1)z^2+\lambda(\lambda+1)z-\lambda^2\big]$，故 $s_n=\mathrm{tr}(T^n)$ 满足三阶 Newton 递推 $s_n=(2\lambda+1)s_{n-1}-\lambda(\lambda+1)s_{n-2}+\lambda^2s_{n-3}$（与 R1761-A 的 $K_4$ 链三阶递推同型）。独立引擎枚举 $2^n$ 个顶点子集并按 $M(A)=\prod_{\text{树分量}}\vert C\vert\cdot2^{u(A)}$ 计数，$n=3..10$ 逐系数零失配。
(ii) 无限链上 BP 精确，$F_B=\log\lambda_1$；真 $F=\frac1n\log\mathrm{tr}(T^n)$。精确恒等式 $\mathcal D_n=F_B-F=-\frac1n\log\big(1+\sum_{j\ge2}(\lambda_j/\lambda_1)^n\big)$，故单环上的 $(U)$ 等价于次主导特征值比之和 $\sum_{j\ge2}(\lambda_j/\lambda_1)^n\le0$：符号完全由环修正的带号相消承担。
(iii) 三次因子判别式 $\Delta(\lambda)=\lambda^2(4\lambda^3-20\lambda^2-4\lambda-3)$，唯一正根 $\lambda_c=5.2191362487415862148$。$\lambda<\lambda_c$ 时次主导谱为共轭复对 $\rho e^{\pm i\theta}$，$\sum_{j\ge2}r_j^n=2\rho^n\cos(n\theta)$（$\lambda=1,2,5$ 上相位预测残差 $<10^{-12}$），符号随环长准周期振荡而非简单奇偶交替；$\lambda>\lambda_c$ 时三根皆正实，$\sum_{j\ge2}r_j^n>0$ 对一切 $n$，故 $\mathcal D_n<0$ 恒成立而 $\vert\mathcal D_n\vert=O(\rho^n/n)\to0$，率级 $(U)$ 仍相容。
(iv) 逐图 Bethe 上界的精确有理反例（`PROVED`）：$(\lambda,n)=(5,3)$ 给 $\tilde Z_{C_3}=\mathrm{tr}(T^3)=416$、$p(z)=z^4-11z^3+30z^2-25z$；$p(371/50)>0$ 且 $p$ 在 $(371/50,\infty)$ 无实根，故 $\lambda_1<371/50$、$\lambda_1^3<(371/50)^3<416$，从而 $F>F_B$。同法 $(\lambda,n)=(20,3)$ 给 $\mathrm{tr}(T^3)=18461$、有理上界 $1229/50$。故 F24 的 1-定向插值载体上「逐图有限 $n$ 的 $F\le F_B$」不是定理；§2.1 的 $(U)$ 只能读作率级 $\limsup_n$ 或 ER-whp 陈述，插值证明链不得逐图闭合。
(v) 临界简并（`HEURISTIC` 定标）：置 $z=\lambda u$ 得精确方程 $u(u-1)^2=\frac1\lambda(u^2-u+1)$，故 $\lambda\to\infty$ 时 $\lambda_{1,2}=\lambda\pm\sqrt\lambda+O(1)$、$r_2=1-\frac2{\sqrt\lambda}+O(\lambda^{-1})$、关联长度 $\xi=1/\log(1/r_2)\approx\frac{\sqrt\lambda}{2}$（$\lambda=10^5$ 给 $r_2=0.9936953502$、$\xi=158.1126$）。在危机点 $\lambda=e^{\beta^*}$ 上长度 $\Theta(\log n)$ 的环不再被 $e^{-\ell/\xi}$ 压制，全部环相干叠加；这解释 $(U)$ 在 $\beta^*$ 附近为何不能由「环修正指数小」闭合，并与 R2144-A 的中等 $c$ 余量外推失效同向。该段为单环模型的机制定标，未证 ER 图。
门：`research/r2347/cycle_bethe_sign.py` 与 `decycling_results/finiten/r2348_cycle_bethe_sign.json`；sympy 精确特征多项式与 $\mathrm{tr}(T^n)$、$2^n$ 子集独立引擎 $8/8$ 零失配、Fraction 有理上界加 `Poly.count_roots` 实根计数 $2/2$ 有效、mpmath dps $=60$ 谱与相位预测。
适用条件与残余：(i)–(iv) 只对 1-定向 site–bond 模型与圈 $C_n$，不直接否定伪森林模型 $Z$ 的 $(U)$（两者差 R2347-A(iii) 的根化税）；(v) 是定标而非定理。$(U)$ 的下一靶精确化为「在率级证明带号环修正和 $\le0$」，其显号载体应为非回溯 resolvent 的 Gram 迹（R2347-A(v)）；P1a 未达成。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2348-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2347-A 给出 $(U)$ 侧的平方—散度相消 $A(\kappa)=h(\kappa)-\kappa\Lambda^{ann}(c\kappa)+\frac{(c\kappa-1)^2}{2c}$、有限 $n$ 逐图望远镜、两侧共用的根化插值 $\mathcal R_G(\alpha)$（$\partial_\alpha^2\log\mathcal R_G=\mathrm{Var}_{\mu_\alpha}(S)\succeq0$）与 $\mathcal D''\succeq0$ 的第二变分归约；R2348-A 在单环 1-定向插值载体上给出精确谱相界 $\lambda_c=5.2191362487415862148$、逐图 Bethe 上界的两枚精确有理反例（$F>F_B$）、次主导相位律 $\sum_{j\ge2}r_j^n=2\rho^n\cos(n\theta)$ 与危机点临界简并 $r_2=1-2/\sqrt\lambda+O(\lambda^{-1})$。

结论：$(U)$ 的逐图有限 $n$ 形态被否证，只能读作率级 $\limsup_n$ 或 ER-whp；其证明链的两个缺口仍为 Bethe 层根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$ 与 $\mathcal D''=\frac1n(\mathrm{Var}_B-\mathrm{Var}_q)\succeq0$，现新增第三个等价靶「带号环修正和在率级 $\le0$」。$(L)$ 侧仍为 $\mathcal K=\{T_{\rm c}\succeq0\}$ 与独立入口 $\delta_{\rm H}\le C$；R2280-A 的八类形态是一个义务。

下一步（§10.5 队首，R2348-A 后）：① 把单环转移矩阵推广到 theta 图与带弦环，用精确有理算术判定带号环修正和的符号与相消律；② 给非回溯 resolvent 的 Gram 迹显号证书，把 $\sum_{j\ge2}r_j^n\le0$ 升为率级定理；③ 固定族上判 $\tilde F_B-F_B\equiv\sigma_B$；④ $(L)$ 侧 $\mathrm{Cross}(U,e)\succeq0$ 与 $A_\Xi\succeq0$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2348-A 后）：① 单环转移矩阵推广到 theta 与带弦环，"
             "用精确有理算术判定 $\\sum_{j\\ge2}r_j^n$ 的符号并找显号相消律（先看 $\\lambda$ "
             "跨 $\\lambda_c$ 的相位变化）；② 给非回溯 resolvent 的 Gram 迹证书，把带号环修正和 "
             "在率级 $\\le0$ 升为定理（与 R2347-A(v) 同一对象）；③ 固定族上判 Bethe 层根化税相消 "
             "$\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；④ $\\mathcal D''\\succeq0$ 的 Schur 补平方和证书；"
             "⑤ $(L)$ 侧 $\\mathrm{Cross}(U,e)\\succeq0$ 与 $A_\\Xi\\succeq0$ 的标量闭式。")

KILL_NEW = ("补充判死（R2348-A）：禁止把 1-定向 site–bond 插值载体的逐图有限 $n$ Bethe 上界当定理"
            "（$C_3$ 上 $\\lambda=5,20$ 的精确有理反例给 $F>F_B$）；禁止用「单环修正指数小」在 "
            "$\\lambda=e^{\\beta^*}$ 处闭合 $(U)$（$r_2=1-2/\\sqrt\\lambda+O(\\lambda^{-1})$、"
            "$\\xi\\approx\\sqrt\\lambda/2$）；禁止把 $\\lambda<\\lambda_c$ 的复相位振荡读成奇偶环交替。")

ERRATUM = ("口径修正（R2348-A）：§2.1 的「$(U)$ 逐图上界 $F_F\\le F_B$」旧读作逐图有限 $n$ 不等式；"
           "替代为率级 $\\limsup_n(F_F-F_B)\\le0$ 或 ER-whp 陈述，依据是 1-定向插值载体上 $C_3$ 的"
           "两枚精确有理反例（$F>F_B$）。$(U)$ 的等价链与 $(L)$ 半边不变。")

REVIEW_NEW = (r"""
R2348 弧审稿结论（顶刊审稿人）：(i)(ii)(iv) 是精确且可独立复核的有限陈述，尤其 (iv) 用「有理上界加实根计数」给出逐图 Bethe 上界的显式证书，符合「agent 提证书、精确算术守门」的证明格式；谱相界 $\lambda_c$ 与相位律把 $(U)$ 的环修正符号从定性猜测升为可判定对象，属路线突破。硬伤三条：其一，模型是 1-定向 site–bond CSP 与圈图，与 P1a 的 ER 伪森林顶点模型相隔 R2347-A(iii) 的根化税与系综两层口径，反例不能直接否定 $(U)$，只能否定证明形态；其二，(v) 的临界简并只是单环定标，$\lambda=e^{\beta^*}$ 的代入混合了空腔（非严格）读数与精确模型，不得进证明链；其三，$\lambda_c$ 是插值载体的谱相界，与 §1 的 $\beta_l$、$c^*$、$\beta^*$ 三个相界尚未建立量纲对应，写「第四个相界」为时尚早。升档路径：先在 theta 图上证明带号环修正和满足同一相位律，再把边—顶点模型转换写成精确恒等式，最后给率级 $\le0$ 的显号证书。改进以通过本审查为准，不以两枚反例成立为准。
""")


def main():
    for name, block in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                        ('KILL', KILL_NEW), ('ERRATUM', ERRATUM),
                        ('REVIEW', REVIEW_NEW)]:
        bad = [ln for ln in block.split('\n') if ln.count('$') % 2]
        assert not bad, (name, bad[:2])
        assert '|' not in block, name
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n')
    b0 = len(src.encode('utf-8'))
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    shutil.copy2(DOC, BAK)

    # 1. status block
    a = src.index('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）')
    b = src.index('### 0.1 对象与目标')
    assert src.count('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）') == 1
    src = src[:a] + S00 + '\n' + src[b:]

    # 2. insert R block after the R2347 diff line (keeps chronological order)
    anchor = '(Δ行 +13, ΔB +6404)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    # 3. qualify the (U) wording in 2.1
    old = ('（$F_F$ 为有限 $\\beta$ 的淬火自由能，$F_B$ 为 Bethe 自由能）。'
           '$(L)$：单点上界')
    assert src.count(old) == 1, src.count(old)
    src = src.replace(
        old,
        ('（$F_F$ 为有限 $\\beta$ 的淬火自由能，$F_B$ 为 Bethe 自由能）；'
         'R2348-A 给 1-定向插值载体的逐图有理反例，故此处须读作率级 '
         '$\\limsup_n$ 或 ER-whp 口径。$(L)$：单点上界'), 1)

    # 4. KILL line
    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    # 5. queue head
    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2347-A 后）')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    # 6. erratum line
    a6 = '### 11.3 口径与实现踩坑（D 表精简）'
    assert src.count(a6) == 1
    src = src.replace(a6, ERRATUM + '\n\n' + a6, 1)

    # 7. review increment
    a7 = '## 12 当前状态、依赖地图与下一步'
    assert src.count(a7) == 1
    src = src.replace(a7, REVIEW_NEW.strip('\n') + '\n\n' + a7, 1)

    # 8. diff
    n1 = src.count('\n') + (0 if src.endswith('\n') else 1)
    trial = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, 0)
    b1 = (len(src.encode('utf-8')) - len('@@DIFF@@') +
          len(trial.encode('utf-8')))
    diff = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, b1 - b0)
    assert src.count('@@DIFF@@') == 1
    src = src.replace('@@DIFF@@', diff, 1)

    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(src)

    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('R2348-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    print('R2348-A occurrences', chk.count('R2348-A'),
          'pipes', chk.count('|'), 'parity_ok', True)


if __name__ == '__main__':
    main()
