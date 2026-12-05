# -*- coding: utf-8 -*-
"""Atomic in-place update for R2359-A (one research round)."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2359_随机图去环数.md')

A00 = '### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）'
A01 = '### 0.1 对象与目标'
A103 = '### 10.3 缺口总表（GAP）'
A12 = '## 12 当前状态、依赖地图与下一步'

R_BLOCK = r"""
**R2359-A（森林型 $U$ 的主行列式恒等式、循环型与对称型双重 no-go；恒等式 `PROVED`，一般 $S\succeq0$ `GAP`）**：
探针头：$\mathcal G$ 为「$S(A,B)\succeq_{\rm coeff}0$ 缺显号平方结构」；发明对象为 $n\times n$ 仿射矩阵 $\mathcal A_U$ 与其伴随；量词为 $6$ 个拓扑（$4$ 森林型、$2$ 循环型）的全部定向与全部 $(s_e,r_e)$ 组合；定义域 $\mathbb N[t,w_v,z_e]$；状态 `PROOF_CANDIDATE` 判为森林型 `PROVED`、两个 no-go `PROVED`、一般不等式 `GAP`。$\mathcal P_1$ 为 $G_U=\det\mathcal A_U$，$\mathcal P_2$ 为 $\mathrm{adj}\mathcal A_U$ 的对称性与 Cauchy–Binet 平方和。三问齐备（零余量、无单调载体、编码税）；逐字替换：把「删—缩边 $e$ 的一次系数」逐字换成「$J^{(e)}$ 加定向秩一的全行列式展开」。对象源 $\geq5$：全一 $2\times2$ 块、Laplacian 块、定向秩一、伴随矩阵、铅笔判别式；$\geq3$ 族为 $E_1,P_2$、$P_3,K_{1,3}$、$K_3,C_4$；最不像两族为星型 $K_{1,3}$ 与三角形 $K_3$。L1 恒等式在整系数多项式环；L2 循环型与对称型只在有限 ansatz 类内判否，不宣称类外定理；L3 恒等式由符号残差 $0$ 承担，no-go 由穷举计数承担。
(i) 主行列式恒等式（`PROVED`）：对无圈 $U$（$n$ 顶点、$m$ 边）取每条边 $e=(i,j)$ 的全一 $2\times2$ 块 $J^{(e)}$ 与定向秩一 $E_{i\to j}$，令 $\mathcal A_U=I+t\,\mathrm{diag}(w_v)+\sum_ez_eJ^{(e)}+\sum_eE_{i\to j}$；则 $\det\mathcal A_U=\sum_{F\subseteq U}z^F\prod_{B\in\mathrm{comps}(F)}\big(1+t\sum_{v\in B}w_v\big)=G_U$ 精确成立，且与每条边的定向选择无关。门：sympy 1.14 在 $E_1,P_2,P_3,K_{1,3}$ 上残差 $0$，命中 $2/4/8/8$ 个（总 ansatz $8/16/64/64$），全部 $2^m$ 个定向均命中，Laplacian 块与无秩一项变体 $0$ 命中。
(ii) 循环型 no-go（`PROVED` 于该 ansatz 类）：$K_3$ 与 $C_4$ 在 $64$ 与 $256$ 个 ansatz 上 $0$ 命中；含圈 $U$ 的 $\mathcal F(U)$ 森林限制不能由同一 $n\times n$ 仿射矩阵承担，与 D-371 一致，并解释 R2356-A 中 $K_4$ 证书规模远大于树型族。
(iii) 对称型 no-go（`PROVED` 于该 ansatz 类）：把定向项放宽为 $s_eE_{i\to j}+r_eE_{j\to i}$、$(s_e,r_e)\in\lbrace0,1\rbrace^2$，四个森林型图共 $152$ 个 ansatz 中 $22$ 个命中恰为「每边取一个方向」，对称解 $(1,1)$ 为 $0$ 个；故 $\mathrm{adj}\mathcal A_U$ 不对称，Cauchy–Binet 的 $\sum_{i,j}(\mathrm{adj}\mathcal A)_{ij}^2b_jc_i$ 平方结构不可用。
(iv) 铅笔判别式 no-go（`PROVED`）：单边 $E_1$ 在六个独立符号重数下 $T^2-4\det A\det B$ 有 $245$ 项、$170$ 个负系数且非完全平方，而 $S=T-2X_AX_B=t^2P$ 有 $41$ 项全正、最小系数 $1$；故 $S$ 的正性既不由 Minkowski 值级不等式、也不由判别式平方承担，必须来自尚未构造的对象。
适用条件：(i) 只对无圈 $U$ 与单一顶点权 $w_v=a_v+b_v+c_v$；(ii)(iii) 为有限 ansatz 类内的形式化 no-go；(iv) 为单基例精确计算。四者均未证 $S\succeq0$ 的一般情形，$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2359/master_matrix_probe.py`、`symmetric_master.py` 与两个落盘 JSON；$4$ 图 $22$ 个行列式残差 $0$、$2$ 循环图 $320$ 个 ansatz 零命中、$152$ 个对称 ansatz 中 $0$ 个对称命中、$245$ 项判别式 $170$ 负且非平方、$41$ 项 $S$ 全正。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2359-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2359-A 给出森林型 $U$ 的精确主行列式恒等式 $G_U=\det\mathcal A_U$，$\mathcal A_U=I+t\,\mathrm{diag}(w_v)+\sum_ez_eJ^{(e)}+\sum_eE_{i\to j}$，定向无关、在 $E_1,P_2,P_3,K_{1,3}$ 上 $22$ 个命中残差 $0$；同时给出双重 no-go：含圈 $K_3,C_4$ 在 $320$ 个 ansatz 上零命中，对称主矩阵在 $152$ 个 ansatz 中零命中，单边铅笔判别式 $245$ 项有 $170$ 负且非平方，而 $S=t^2P$ 的 $41$ 项仍全正。

结论：$\det\mathcal A_U$ 的 Cauchy–Binet 平方路径被对称性 no-go 封死，Minkowski 判别式路径被符号 no-go 封死；$S\succeq0$ 的正性必须来自尚未构造的第三对象，森林型与循环型的二分与 D-371 同源。

下一步（§10.5 队首，R2359-A 后）：① 构造非对称 $2$-jet 主矩阵（秩一顶点扰动）并检验 Plücker 恒等式 $\det M_U=\mathrm{tr}(\mathrm{adj}\mathcal A\,b\,\mathrm{adj}\mathcal A\,c)-\det\mathcal A\cdot\mathrm{tr}(\mathrm{adj}\mathcal A\,d)$，或给类外形式化 no-go；② 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；③ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ 边集森林到顶点集伪森林的口径转换恒等式；⑤ 若 SOS 路线判死则正式登记并切换主攻。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2359-A 后）：① 构造非对称 $2$-jet 主矩阵（秩一顶点扰动）"
             "并检验 Plücker 恒等式 $\\det M_U=\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,b\\,\\mathrm{adj}\\mathcal A\\,c)"
             "-\\det\\mathcal A\\cdot\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,d)$，或给类外形式化 no-go；"
             "② 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
             "③ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；"
             "④ 边集森林到顶点集伪森林的口径转换恒等式；"
             "⑤ 若 SOS 路线判死则正式登记并切换主攻。")
KILL_NEW = ("补充判死（R2359-A）：禁止用对称主矩阵的 Cauchy–Binet 平方和证 $S\\succeq0$"
             "（$152$ 个 ansatz 中 $0$ 个对称命中）；禁止用 $T^2-4\\det A\\det B$ 的平方性或 "
             "Minkowski 值级不等式定 $S$ 的符号（$245$ 项 $170$ 负、非完全平方）；"
             "禁止把森林型 $G_U=\\det\\mathcal A_U$ 外推到含圈 $U$（$K_3,C_4$ 零命中）；"
             "禁止把 ansatz 类内的零命中写成类外的绝对 no-go。")
REVIEW_NEW = r"""
R2359 弧审稿结论（顶刊审稿人）：森林型 $U$ 的显式主行列式恒等式是本弧的真实增量，把 $G_U$ 从组合和升级为 $n\times n$ 行列式，且定向无关性给出 $2^m$ 重可复核结构；同时用 $320$ 个循环型 ansatz 与 $152$ 个对称 ansatz 的零命中、以及 $245$ 项判别式的 $170$ 个负系数，把两条最自然的平方路线同时封死，属于机制层面的诚实定位。硬伤三条：其一，(i) 只复现五计数中的 $g$ 分量，$u,v,w$ 含顶点数据的二次型，未由同一 $2$-jet 行列式产生，故主矩阵目前只是 $G_U$ 的重写、对 $\det M_U$ 无直接杠杆；其二，(ii)(iii) 的 no-go 只在有限 ansatz 类内成立，作者虽已标注，但把它写成「平方路径被封死」仍偏强；其三，连续十二弧未给 $(U)$ 侧任何新不等式，P1a 状态无变化。升档路径：下弧必须构造能同时产生四个分量的秩一顶点扰动 $2$-jet 并验证 Plücker 恒等式，或把 SOS 路线正式判死并转 theta 图 $\mathrm{LS}$；不得再以 ansatz 计数增长代替不等式。改进以通过本审查为准，不以 $22$ 个行列式残差 $0$ 为准。
"""


def main():
    for name, blk in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                      ('KILL', KILL_NEW), ('REVIEW', REVIEW_NEW)]:
        bad = [ln for ln in blk.split('\n') if ln.count('$') % 2]
        assert not bad, (name, bad[:2])
        assert '|' not in blk, name
        assert '\r' not in blk and '\t' not in blk
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        src = f.read()
    n0 = src.count('\n')
    b0 = len(src.encode('utf-8'))
    os.makedirs(os.path.dirname(BAK), exist_ok=True)
    shutil.copy2(DOC, BAK)

    assert src.count(A00) == 1 and src.count(A01) == 1
    a, b = src.index(A00), src.index(A01)
    src = src[:a] + S00 + '\n' + src[b:]

    anchor = '(Δ行 +12, ΔB +4639)'
    assert src.count(anchor) == 1, src.count(anchor)
    src = src.replace(anchor, anchor + '\n' + R_BLOCK.strip('\n'), 1)

    assert src.count(A103) == 1
    src = src.replace(A103, KILL_NEW + '\n\n' + A103, 1)

    lines = src.split('\n')
    hits = [i for i, ln in enumerate(lines) if ln.startswith('当前队首（')]
    assert len(hits) == 1, hits
    lines[hits[0]] = QUEUE_NEW
    src = '\n'.join(lines)

    assert src.count(A12) == 1
    src = src.replace(A12, REVIEW_NEW.strip('\n') + '\n\n' + A12, 1)

    n1 = src.count('\n') + (0 if src.endswith('\n') else 1)
    base_bytes = len(src.encode('utf-8')) - len('@@DIFF@@')
    dB = 0
    for _ in range(16):
        cand = '(Δ行 %+d, ΔB %+d)' % (n1 - n0, dB)
        new_dB = base_bytes + len(cand.encode('utf-8')) - b0
        if new_dB == dB:
            break
        dB = new_dB
    diff = cand
    assert src.count('@@DIFF@@') == 1
    src = src.replace('@@DIFF@@', diff, 1)
    with io.open(DOC, 'w', encoding='utf-8', newline='') as f:
        f.write(src)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        chk = f.read()
    assert chk.count('@@DIFF@@') == 0 and chk.count('R2359-A') >= 2
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))


if __name__ == '__main__':
    main()
