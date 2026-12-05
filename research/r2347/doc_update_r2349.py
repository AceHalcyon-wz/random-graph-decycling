# -*- coding: utf-8 -*-
"""Atomic in-place update for R2349-A (third loop iteration)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2349_随机图去环数.md')

R_BLOCK = r"""
**R2349-A（$(U)$ 靶心重定标：率级谱隙恒等式、第二变分凸性判据的否证与两侧同型；`PROVED` 有限加 no-go）**：(i) 在 R2348-A 的单环载体上 $\mathcal D_n(\beta)=-\frac1n\log\big(1+\sum_{j\ge2}r_j^n\big)$，由 $\rho_2=\max_{j\ge2}\vert r_j\vert<1$（$\lambda=1/2/5/20$ 给 $0.2821/0.2858/0.2482/0.6259$）得 $\lim_{n\to\infty}\mathcal D_n=0$，即率级 $(U)$ 等式 $\limsup_n(F-F_B)=0$ 无条件成立，而逐图不等式与符号均可失败。故 $(U)$ 的真实内容不是「Bethe 值在有限 $n$ 为上界」，而是「环修正带号和的次指数性」：$(U)\iff\limsup_n\frac1n\log\big(1+\sum_{j\ge2}r_j(G_n)^n\big)\le0$；固定维数时该式由谱隙免费，ER 上转移矩阵维数 $\asymp2^{\Theta(n)}$ 使谱隙不足，必须由跨项相消承担。
(ii) 对抗审查否证（no-go）：R2347-A(iv) 的充分条件 $\mathcal D''\succeq0$ 在该可解载体上普遍失效——$\lambda\in\{1,2,5,6,10,20\}$ 乘 $n\in\{3,4,5,6,8,10,20\}$ 的 $42$ 个判决点仅 $7$ 点满足（$\lambda=5/6/10$ 各 $0/7$），$\mathcal D''$ 在 $(\lambda,n)=(2,3)$ 达 $-0.0281$。故第二变分凸性不能作 $(U)$ 的通用证明路线；R2347-A(iv) 降为「仅在 $\mathcal D''\ge0$ 可独立证成的窗口内可用」的条件工具。逐图 $\mathcal D$ 的符号与率级极限无关：四个 $\lambda$ 的 $n\le160$ 率级门全过与 $42$ 点凸性大面积失败同时成立。
(iii) 两侧同型（结构迁移）：$(L)$ 的 $\frac1n\log N_{k_{\max}}=o(1)$ 与 $(U)$ 的 $\frac1n\log\big(1+\sum_{j\ge2}r_j^n\big)=o(1)$ 都是「指数多个带号项的次指数性」，与 R1747-A 的统一障碍 UO 同一形状。这把 $(U)$ 的队首从「第一变分符号」（R2346-A）与「第二变分凸性」（R2347-A）重定标为「带号环修正和的次指数性」，并给出可判定判据；不蕴含 $(L)$ 或 P1a。
门：`research/r2347/cycle_convexity_probe.py` 与 `decycling_results/finiten/r2349_cycle_convexity_probe.json`；mpmath dps $=50$、$4\times4$ 精确特征多项式、五点模板二阶导、$4$ 个 $\lambda$ 的 $n\le160$ 率级门与 $6\times7=42$ 个凸性判决点。
适用条件：载体是 1-定向单环模型；(i) 的 $\limsup$ 判据对 ER 是推广而非定理；(iii) 的同型是结构观察，不构成蕴含。P1a 未达成。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2349-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2347-A 给出平方—散度相消、有限 $n$ 望远镜、根化插值 $\mathcal R_G(\alpha)$ 的 Gram 凸性与 $\mathcal D''\succeq0$ 归约；R2348-A 给出单环插值载体的精确谱相界 $\lambda_c=5.2191362487415862148$、逐图 Bethe 上界的两枚精确有理反例与危机点临界简并 $r_2=1-2/\sqrt\lambda+O(\lambda^{-1})$；R2349-A 用 $42$ 点判别否证 $\mathcal D''\succeq0$ 作通用判据，并把 $(U)$ 靶心重定标为「带号环修正和的次指数性」$\limsup_n\frac1n\log(1+\sum_{j\ge2}r_j^n)\le0$。

结论：$(U)$ 的逐图有限 $n$ 形态与第二变分凸性路线均已否证；率级 $(U)$ 在固定维数载体上由谱隙 $\rho_2<1$ 免费成立，ER 侧的唯一困难是指数多项带号和的次指数性，与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型（R1747-A 的 UO）。$(L)$ 侧仍为 $\mathcal K=\{T_{\rm c}\succeq0\}$ 与独立入口 $\delta_{\rm H}\le C$；R2280-A 的八类形态是一个义务。

下一步（§10.5 队首，R2349-A 后）：① 把单环谱隙恒等式推广到 theta 与带弦环，判定带号环修正和的次指数性是否由局部谱隙传递；② 构造指数多项带号和的显号证书（非回溯 resolvent 的 Gram 迹、Schur 补或行列式表示），目标是把 $\sum_{j\ge2}r_j^n$ 写成平方和或可判定的次指数对象；③ 固定族上判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ $(L)$ 侧 $\mathrm{Cross}(U,e)\succeq0$ 与 $A_\Xi\succeq0$；⑤ 边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2349-A 后）：① 单环谱隙恒等式推广到 theta 与带弦环，"
             "判定带号环修正和的次指数性是否由局部谱隙传递；② 构造指数多项带号和的显号证书"
             "（非回溯 resolvent 的 Gram 迹、Schur 补或行列式表示），把 $\\sum_{j\\ge2}r_j^n$ "
             "写成平方和或可判定的次指数对象；③ 固定族判根化税相消 "
             "$\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；④ $(L)$ 侧 $\\mathrm{Cross}(U,e)\\succeq0$ "
             "与 $A_\\Xi\\succeq0$ 的标量闭式；⑤ 边集森林到顶点集伪森林的口径转换恒等式。")

KILL_NEW = ("补充判死（R2349-A）：禁止把 $\\mathcal D''\\succeq0$ 当 $(U)$ 的通用判据"
            "（单环载体 $42$ 个判决点仅 $7$ 点成立，$\\lambda=5/6/10$ 全 $0/7$）；"
            "禁止由「逐图 $\\mathcal D$ 符号」推率级 $(U)$（两者无关）；"
            "禁止把固定维数谱隙 $\\rho_2<1$ 直接外推到维数 $\\asymp2^{\\Theta(n)}$ 的 ER 转移矩阵。")

ERRATUM = ("适用域收窄（R2349-A）：R2347-A(iv) 的 $\\mathcal D''\\succeq0$ 归约由「$(U)$ 的"
           "第二变分判据」降为「仅在 $\\mathcal D''\\ge0$ 可独立证成的窗口内可用的条件工具」；"
           "条件定理本身不变，其假设在单环载体上被 $42$ 点判别否证为不普遍。")

REVIEW_NEW = (r"""
R2349 弧审稿结论（顶刊审稿人）：本弧的价值在于对自己上一弧提出的充分条件做判别性否证，并把 $(U)$ 的靶心从「符号/凸性」重定标为「指数多项带号和的次指数性」；这一重定标与 $(L)$ 的 $N_{k_{\max}}=e^{o(n)}$ 同型，是本项目首个把两侧统一到同一证明格式的陈述。硬伤三条：其一，(ii) 的 $42$ 点判别全部来自固定维数 $4\times4$ 转移矩阵，$\mathcal D''$ 的五点模板二阶导虽在 dps $=50$ 下稳定，但「不普遍」不等于「ER 物理点上不成立」，须补 $\beta=\beta^*$ 附近的定向门；其二，(i) 的 $\limsup$ 判据对 ER 只是形式推广，$\{r_j(G_n)\}$ 的定义（非回溯算子还是插值转移矩阵）未固定，无法直接判定；其三，(iii) 的「同型」是结构类比，未给任何一侧对另一侧的蕴含或证书迁移，不得当作 P1a 的合并。升档路径：先固定 $r_j$ 的算子定义并在 theta 图上算精确谱，再给带号和的 Gram/行列式显式证书，最后把 $(U)$ 与 $(L)$ 的两条次指数性写进同一复形。改进以通过本审查为准，不以三点重定标为准。
""")


def main():
    for name, block in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                        ('KILL', KILL_NEW), ('ERRATUM', ERRATUM),
                        ('REVIEW', REVIEW_NEW)]:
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

    anchor = '(Δ行 +14, ΔB +5526)'
    assert src.count(anchor) == 1
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    a4 = '### 10.3 缺口总表（GAP）'
    assert src.count(a4) == 1
    src = src.replace(a4, KILL_NEW + '\n\n' + a4, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines)
            if ln.startswith('当前队首（2026-11-07 轮末，R2348-A 后）')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    a6 = '### 11.3 口径与实现踩坑（D 表精简）'
    assert src.count(a6) == 1
    src = src.replace(a6, ERRATUM + '\n\n' + a6, 1)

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
    assert chk.count('R2349-A') >= 2 and chk.count('@@DIFF@@') == 0
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    print('R2349-A occurrences', chk.count('R2349-A'), 'pipes', chk.count('|'))


if __name__ == '__main__':
    main()
