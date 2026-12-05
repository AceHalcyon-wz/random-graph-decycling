# -*- coding: utf-8 -*-
"""Atomic in-place update for R2350-A (fourth loop iteration)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2350_随机图去环数.md')

R_BLOCK = r"""
**R2350-A（谱隙定理、危机点绝对值界的 no-go 与 $(U)$ 靶心定稿；单环 `PROVED`，ER 定标 `HEURISTIC`）**：(i) 单环转移矩阵 $T$ 的元素全在 $\{0,1,\lambda\}$ 且 $T_{00}=1>0$，故 $T$ 本原；Perron–Frobenius 给唯一最大模正特征值，$\rho_2=\max_{j\ge2}\vert\lambda_j\vert/\lambda_1<1$ 对一切 $\lambda>0$ 严格，从而 $\lim_n\frac1n\log(1+\sum_{j\ge2}r_j^n)=0$。这把 R2349-A(i) 由门读数升为 `PROVED` 定理：固定维数载体上率级 $(U)$ 等式无条件成立，与 $\mathcal D$ 的符号、凸性无关。
(ii) 危机点定标：缩放方程 $u(u-1)^2=\lambda^{-1}(u^2-u+1)$（$u=z/\lambda$）给 $\rho_2=1-2\lambda^{-1/2}+O(\lambda^{-1})$、$\gamma=-\log\rho_2=2\lambda^{-1/2}+O(\lambda^{-1})$。用 §1 锁定 $\beta^*$ 得 $\gamma(c)=5.579\times10^{-10}/1.889\times10^{-5}/6.811\times10^{-4}/5.147\times10^{-4}/3.052\times10^{-3}$（$c=3/4/6/8/10$），逐位吻合 $2e^{-\beta^*/2}$。故物理点上 $\rho_2^{\ell}\approx1$ 对长度 $\ell=O(\log n)$ 的一切环成立，环修正的绝对值上界随环族数增长而发散，三角不等式原理上不能闭合 $(U)$；唯一可能路线是带号相消（O2/R576-A 在 $(U)$ 侧的对应）。
(iii) 靶心定稿：$(U)$ 的全部剩余内容是把指数多个带号环修正项写成显号对象（Gram 行列式、Schur 补、非回溯 resolvent 的 $\det(I-\mathcal B)$），使 $\frac1n\log\mathrm{LS}\le0$ 且不指数增长；与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型（R1747-A UO）。R2346-A 的第一变分符号开放、R2347-A 的第二变分凸性被 $42$ 点否证、R2349-A 的谱隙免费式在维数随 $n$ 增长时失效，三者均不是 ER 侧可行判据。
门：`research/r2347/spectral_gap_bound.py` 与 `decycling_results/finiten/r2350_spectral_gap_bound.json`；sympy 判别式与本原性符号门、mpmath dps $=50$ 的缩放三次方程 Newton 根、五个锁定 $\beta^*$ 的 $\rho_2$ 与 $\gamma$ 对 $2e^{-\beta^*/2}$ 对撞。
适用条件：(ii) 把单环载体的 $\rho_2$ 与空腔 $\beta^*$（非严格读数）拼接，属启发式定标，不入证明链；(iii) 是路线判决而非定理。P1a 未达成。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2350-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2347-A 给出平方—散度相消、有限 $n$ 望远镜、根化插值 $\mathcal R_G(\alpha)$ 的 Gram 凸性；R2348-A 给单环插值载体的精确谱相界 $\lambda_c=5.2191362487415862148$ 与逐图 Bethe 上界的两枚精确有理反例；R2349-A 否证 $\mathcal D''\succeq0$ 作通用判据并把 $(U)$ 重定标为「带号环修正和的次指数性」；R2350-A 用 Perron–Frobenius 把固定维数载体的率级 $(U)$ 等式升为定理，并在危机点给出 $\gamma=-\log\rho_2=2e^{-\beta^*/2}+O(e^{-\beta^*})$ 的绝对值界 no-go。

结论：$(U)$ 的逐图形态、凸性判据、谱隙免费式三条路线均已定位或否证；其唯一剩余形态是把指数多个带号环修正项写成显号对象（$\det(I-\mathcal B)$、Gram 行列式或 Schur 补）使 $\frac1n\log\mathrm{LS}\le0$ 且次指数，与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型（R1747-A UO）。$(L)$ 侧仍为 $\mathcal K=\{T_{\rm c}\succeq0\}$ 与独立入口 $\delta_{\rm H}\le C$；R2280-A 的八类形态是一个义务。

下一步（§10.5 队首，R2350-A 后）：① 固定 $r_j$ 的算子定义（非回溯算子）并在 theta 图上算精确谱，把带号和写成有限显式多项式；② 给 $\mathrm{LS}=\det(I-\mathcal B)$ 的精确形式并搜显号证书（交错级数、Gram 迹或逐 cell 系数证书）；③ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ $(L)$ 侧 $\mathrm{Cross}(U,e)\succeq0$ 与 $A_\Xi\succeq0$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2350-A 后）：① 固定 $r_j$ 的算子定义（非回溯算子）"
             "并在 theta 图上算精确谱，把带号和写成有限显式多项式；② 给 "
             "$\\mathrm{LS}=\\det(I-\\mathcal B)$ 的精确形式并搜显号证书（交错级数、"
             "Gram 迹或逐 cell 系数证书）；③ 固定族判根化税相消 "
             "$\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；④ $(L)$ 侧 "
             "$\\mathrm{Cross}(U,e)\\succeq0$ 与 $A_\\Xi\\succeq0$；"
             "⑤ 边集森林到顶点集伪森林的口径转换恒等式。")

KILL_NEW = ("补充判死（R2350-A）：禁止用绝对值界（三角不等式）估计环修正和"
            "（危机点 $\\gamma=-\\log\\rho_2=2e^{-\\beta^*/2}\\to0$，环族数增长使"
            "逐项绝对值和发散）；禁止把 $\\rho_2$ 的单环定标直接当 ER 图的谱隙"
            "（维数与环族数随 $n$ 增长）；禁止把空腔 $\\beta^*$ 读数写进严格常数链。")

REVIEW_NEW = (r"""
R2350 弧审稿结论（顶刊审稿人）：(i) 用本原矩阵的 Perron–Frobenius 把率级等式从数值门升为定理，是干净且可复核的一步；(ii) 的 $\gamma=2e^{-\beta^*/2}$ 定标把「环修正为什么不能在危机点忽略」量化，并给出 $(U)$ 侧与 O2 同型的 no-go，是可发表的结构诊断。硬伤三条：其一，(ii) 混合了单环载体的精确 $\rho_2$ 与空腔（非严格）$\beta^*$，量纲与模型均不同，只能作启发式，不得写成「危机点谱隙」；其二，(iii) 的 $\det(I-\mathcal B)$ 只是候选显号对象，本项目尚未给出 loop calculus 在该模型上的精确形式，存在把猜想当路线图的风险；其三，四轮连续把 $(U)$ 靶心重定标三次（符号 $\to$ 凸性 $\to$ 次指数性 $\to$ 显号和），每次都以固定小族门为依据，尚未产生任何 ER 尺度上的新不等式，审稿人会要求给出一条在 $n\to\infty$ 上与 P1a 直接挂钩的陈述。升档路径：先在 theta 图上写 $\mathrm{LS}$ 的有限闭式并验证其符号，再把同一闭式移植到 ER 2-核的块割树 fan，最后给 $\frac1n\log\mathrm{LS}\le0$ 的显式证书。改进以通过本审查为准，不以四轮台账齐备为准。
""")


def main():
    for name, block in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                        ('KILL', KILL_NEW), ('REVIEW', REVIEW_NEW)]:
        assert not [ln for ln in block.split('\n') if ln.count('$') % 2], name
        assert '|' not in block, name
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n')
    b0 = len(src.encode('utf-8'))
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    shutil.copy2(DOC, BAK)

    a = src.index('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）')
    b = src.index('### 0.1 对象与目标')
    assert src.count('### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）') == 1
    src = src[:a] + S00 + '\n' + src[b:]

    anchor = '(Δ行 +12, ΔB +4160)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2349-A 后）')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    a7 = '## 12 当前状态、依赖地图与下一步'
    assert src.count(a7) == 1
    src = src.replace(a7, REVIEW_NEW.strip('\n') + '\n\n' + a7, 1)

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
    assert chk.count('R2350-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    print('R2350-A occurrences', chk.count('R2350-A'))


if __name__ == '__main__':
    main()
