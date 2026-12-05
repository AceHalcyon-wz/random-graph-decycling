# -*- coding: utf-8 -*-
"""Atomic in-place update for R2351-A (fifth loop iteration)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2351_随机图去环数.md')

R_BLOCK = r"""
**R2351-A（ER 尺度上的相消指数判据；严格环计数加 `HEURISTIC` $\beta^*$ 输入）**：(i) 用 §0.1 的严格环计数上界 $\mathbb E[\#L\text{-环}]\le\kappa^L/(2L)$（$\kappa=c$），若长度 $L$ 的环对 loop-series 余项的绝对值贡献 $\le e^{-\gamma L}$，则绝对值界 $\sum_{L\ge3}\frac{\kappa^L}{2L}e^{-\gamma L}=\frac12\log\frac1{1-\kappa e^{-\gamma}}$ 收敛当且仅当 $\gamma>\log\kappa$。
(ii) 用 R2350-A 的 $\gamma(c)=2e^{-\beta^*/2}+O(e^{-\beta^*})$ 与锁定 $\beta^*=44/23.14/15.97/16.53/12.97$ 得 $\gamma\le3.053\times10^{-3}$，而 $\log\kappa=\log c\in[1.0986,2.3026]$；$\log\kappa/\gamma$ 最小 $754.4$（$c=10$）、最大 $1.97\times10^9$（$c=3$），$\kappa e^{-\gamma}>1$ 在五个工作点全部成立。故逐项绝对值和（三角不等式、谱隙逐项界、环枚举上界）在 ER 尺度上原理上发散，$(U)$ 的证明必须给出带号相消，且所需相消指数至少 $\log c$（$1.10$–$2.30$ nats 每环长）。
(iii) 与 P1a 挂钩：把 R2349-A/R2350-A 的「次指数性」定量化为 $n\to\infty$ 尺度的必要判据——$\frac1n\log\mathrm{LS}\le0$ 要求环修正带号和在指数增长 $e^{L\log c}$ 的族上相消到 $o(n)$，与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型。证书目标定为：构造 $\mathrm{LS}$ 的 Gram 或行列式表示，使相消指数 $\ge\log c$ 由代数结构读出而非由估计给出。
门：`research/r2347/cancellation_exponent.py` 与 `decycling_results/finiten/r2351_cancellation_exponent.json`；mpmath dps $=50$，$c=3/4/6/8/10$ 五点全发散、最小比值 $754.370271482$。
适用条件：(i) 的环计数上界严格，(ii) 的 $\gamma$ 依赖空腔 $\beta^*$（非严格）与单环载体定标，故整条是「给定 $\beta^*$ 的严格不等式」而非 P1a 的严格定理；$\kappa$ 取 $c$ 是 §0.1 口径，改取 $c-1$ 对 $c>2$ 结论不变。P1a 未达成。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2351-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

本弧五轮的净增量：R2347-A 给平方—散度相消、有限 $n$ 望远镜、根化插值 $\mathcal R_G(\alpha)$ 的 Gram 凸性；R2348-A 给单环插值载体的精确谱相界 $\lambda_c=5.2191362487415862148$ 与逐图 Bethe 上界的两枚精确有理反例；R2349-A 否证 $\mathcal D''\succeq0$ 并把 $(U)$ 重定标为带号环修正和的次指数性；R2350-A 用 Perron–Frobenius 把固定维数率级等式升为定理并给危机点绝对值界 no-go；R2351-A 用严格环计数把该 no-go 定量化为 ER 尺度的相消指数判据 $\ge\log c$（五点比值 $754$–$1.97\times10^9$）。

结论：$(U)$ 的逐图形态、凸性判据、谱隙免费式、绝对值界四条路线均已定位或否证；唯一剩余形态是把指数多个带号环修正项写成显号对象（$\det(I-\mathcal B)$、Gram 行列式或 Schur 补），使相消指数 $\ge\log c$ 且 $\frac1n\log\mathrm{LS}\le0$，与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型（R1747-A UO）。$(L)$ 侧仍为 $\mathcal K=\{T_{\rm c}\succeq0\}$ 与独立入口 $\delta_{\rm H}\le C$。

下一步（§10.5 队首，R2351-A 后）：① 固定 $r_j$ 的算子定义并在 theta 图上写 $\mathrm{LS}$ 的有限闭式，验证相消指数是否 $\ge\log c$；② 给 $\mathrm{LS}=\det(I-\mathcal B)$ 的精确形式与显号证书（交错级数、Gram 迹、逐 cell 系数证书）；③ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ $(L)$ 侧 $\mathrm{Cross}(U,e)\succeq0$ 与 $A_\Xi\succeq0$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2351-A 后）：① 固定 $r_j$ 的算子定义并在 theta 图上写 "
             "$\\mathrm{LS}$ 的有限闭式，验证相消指数是否 $\\ge\\log c$；② 给 "
             "$\\mathrm{LS}=\\det(I-\\mathcal B)$ 的精确形式与显号证书（交错级数、Gram 迹、"
             "逐 cell 系数证书）；③ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；"
             "④ $(L)$ 侧 $\\mathrm{Cross}(U,e)\\succeq0$ 与 $A_\\Xi\\succeq0$；"
             "⑤ 边集森林到顶点集伪森林的口径转换恒等式。")

KILL_NEW = ("补充判死（R2351-A）：禁止用任何逐项绝对值和（环枚举上界、谱隙逐项界、三角不等式）"
            "估计 loop-series 余项（$\\kappa e^{-\\gamma}>1$ 于 $c=3..10$ 全部工作点，"
            "所需相消指数 $\\ge\\log c$）；禁止把「相消指数 $\\ge\\log c$」的必要性"
            "读作充分性或证书已存在。")

REVIEW_NEW = (r"""
R2351 弧审稿结论（顶刊审稿人）：本条回应了 R2350 审稿提出的「尚未产生 ER 尺度新陈述」硬伤：用 §0.1 的严格环计数把绝对值界的失效定量化为 $\gamma>\log\kappa$ 的判据，并给出 $\log\kappa/\gamma\ge754$ 的显式缺口，属可复核且与 P1a 直接挂钩的必要条件。硬伤三条：其一，$\gamma$ 来自单环载体与空腔 $\beta^*$ 的拼接，判据是「给定 $\beta^*$ 的严格不等式」，不是无条件定理；其二，$e^{-\gamma L}$ 的逐环权重上界未在 ER 图上证明，只是单环模型的定标，故 $\log c$ 是所需相消指数的下界估计而非精确值；其三，仍未给出任何显号证书，五轮累计把 $(U)$ 的困难定位得越来越准，却没有缩短其证明链长度。升档路径：必须在 theta 或 ER 2-核块割树上写出 $\mathrm{LS}$ 的有限闭式并实际观察到 $\ge\log c$ 的相消，否则继续重定标不产生顶刊增量。改进以通过本审查为准。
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

    anchor = '(Δ行 +10, ΔB +3732)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2350-A 后）')]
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
    assert chk.count('R2351-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))


if __name__ == '__main__':
    main()
