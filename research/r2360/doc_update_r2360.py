# -*- coding: utf-8 -*-
"""Atomic in-place update for R2360-A; also corrects two R2359-A statements."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2360_随机图去环数.md')

A00 = '### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）'
A01 = '### 0.1 对象与目标'
A103 = '### 10.3 缺口总表（GAP）'
A12 = '## 12 当前状态、依赖地图与下一步'

R_BLOCK = r"""
**R2360-A（主矩阵伴随的隐藏符号对称性、对角 $2$-jet 提升的形式化 no-go；两者 `PROVED`，一般 $S\succeq0$ `GAP`）**：
探针头：$\mathcal G$ 为 R2359-A(iii)「对称主矩阵不存在」被读作平方路线封死；发明对象为 $\mathrm{adj}\mathcal A_U$ 的转置乘积 $(\mathrm{adj}\mathcal A)_{ij}(\mathrm{adj}\mathcal A)_{ji}$；量词为四个森林型拓扑的全部 $n^2$ 个矩阵元对与六个独立符号重数的单边基例；定义域 $\mathbb N[t,w_v,z_e,a_v,b_v,c_v]$；状态 `PROOF_CANDIDATE` 判为两个 `PROVED` 加一个 `GAP`。$\mathcal P_1$ 为伴随的符号对称性，$\mathcal P_2$ 为对角 $2$-jet 提升可解性。三问齐备；逐字替换：把「矩阵对称」逐字换成「伴随的转置乘积系数非负」。对象源 $\geq5$：伴随矩阵、全 minors、$2$-jet 行列式、Plücker 关系、秩一扰动；$\geq3$ 族为 $E_1,P_2$、$P_3,K_{1,3}$、六个符号重数的单边基例；最不像两族为星型 $K_{1,3}$ 与有理函数 $\beta_0$。L1 恒等式与整除均在整系数多项式环；L2 符号对称性只在四个森林型拓扑上验，不外推含圈 $U$；L3 no-go 由精确多项式除法余式承担，不靠数值。
(i) 隐藏符号对称性（`PROVED` 于四个森林型拓扑）：尽管 $\mathcal A_U$ 非对称、$\mathrm{adj}\mathcal A_U$ 本身含 $3/18/96/81$ 个负系数（$E_1,P_2,P_3,K_{1,3}$），全部 $n^2$ 个转置乘积 $(\mathrm{adj}\mathcal A)_{ij}(\mathrm{adj}\mathcal A)_{ji}$ 在 $(t,w_v,z_e)$ 上**零负系数**，非对角负乘积 $0$；$\det\mathcal A_U=G_U$ 亦零负。故 $2$-jet Plücker 公式的首项 $\mathrm{tr}(\mathrm{adj}\mathcal A\,b\,\mathrm{adj}\mathcal A\,c)=\sum_{i,j}(\mathrm{adj}\mathcal A)_{ij}(\mathrm{adj}\mathcal A)_{ji}b_jc_i$ 对 $b,c\succeq_{\rm coeff}0$ 系数级非负，无需 $\mathcal A_U$ 对称；R2359-A(iii) 的结论由「平方结构不可用」补正为「对称写法不可用、一般平方结构存活」。
(ii) 对角 $2$-jet 提升 no-go（`PROVED`）：若四个生成函数是 $\det(\mathcal A+\varepsilon\,\mathrm{diag}\beta+\delta\,\mathrm{diag}\gamma-\varepsilon\delta\,\mathrm{diag}d)$ 的 $2$-jet 系数，则 $U_U=\mathrm{tr}(\mathrm{adj}\mathcal A\,\mathrm{diag}\beta)$。单边基例消元得 $\beta_0=\mathrm{RHS}/[t(w_1-w_0)]$、$\mathrm{RHS}=u_0g_1+u_1g_0-g_0u_{01}$；精确多项式除法余式为含 $-a_0^2b_0t^3$ 等 $14$ 项的非零多项式，$\beta_0$ 的分母恰为 $a_0-a_1+b_0-b_1+c_0-c_1$，故不存在多项式对角提升。原因是块级 $u_B=a_B(b_B+c_B)t^2$ 对顶点数据为二次型，对角扰动只能产生一次型。
(iii) 剩余义务精确化（`GAP`）：要由 (i) 闭合 $S\succeq0$，必须构造能同时产生四个分量的**秩一或更高 jet 顶点扰动**，并验证 $\det M_U=\mathrm{tr}(\mathrm{adj}\mathcal A\,b\,\mathrm{adj}\mathcal A\,c)-\det\mathcal A\cdot\mathrm{tr}(\mathrm{adj}\mathcal A\,d)$；该项未完成，$S\succeq0$ 仍无纸面证明，$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
适用条件：(i) 只在四个森林型拓扑与单一顶点权 $w_v$ 上验证；(ii) 为单边基例的精确代数 no-go，不排除非对角但同为多项式的 $2$-jet；(iii) 的 Plücker 公式尚属候选恒等式。
门：`research/r2360/adjugate_square.py`、`diagonal_twojet_nogo.py` 与两个落盘 JSON；$4$ 图共 $30$ 个矩阵元对零负、伴随本身 $198$ 个负系数、$6$ 组整数重数抽查、精确除法余式 $14$ 项非零、$\det\mathcal A_U-G_U$ 残差 $0$。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2360-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2360-A 在 R2359-A 的非对称主矩阵上发现隐藏符号对称性：$\mathrm{adj}\mathcal A_U$ 虽含 $3/18/96/81$ 个负系数，其 $n^2$ 个转置乘积 $(\mathrm{adj}\mathcal A)_{ij}(\mathrm{adj}\mathcal A)_{ji}$ 在 $E_1,P_2,P_3,K_{1,3}$ 上全部系数级非负，故 Cauchy–Binet 平方结构不依赖矩阵对称性、R2359-A 的「平方路线封死」结论被补正；同时给出对角 $2$-jet 提升的精确 no-go：$\beta_0$ 必带分母 $a_0-a_1+b_0-b_1+c_0-c_1$，多项式除法余式 $14$ 项非零。

结论：平方路线重新开放，但入口从「对角扰动」移到「秩一或更高 jet 顶点扰动」；块级 $u_B$ 对顶点数据是二次型，是全部对角化尝试失败的共同根因。

下一步（§10.5 队首，R2360-A 后）：① 构造秩一 $2$-jet 扰动并验证 Plücker 恒等式 $\det M_U=\mathrm{tr}(\mathrm{adj}\mathcal A\,b\,\mathrm{adj}\mathcal A\,c)-\det\mathcal A\cdot\mathrm{tr}(\mathrm{adj}\mathcal A\,d)$；② 把伴随符号对称性从森林型 $U$ 推广到含圈 $U$ 或给类外 no-go；③ 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；④ 固定族判根化税相消与边集森林到顶点集伪森林的口径转换恒等式。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2360-A 后）：① 构造秩一 $2$-jet 顶点扰动并验证 Plücker "
             "恒等式 $\\det M_U=\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,b\\,\\mathrm{adj}\\mathcal A\\,c)"
             "-\\det\\mathcal A\\cdot\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,d)$；"
             "② 把伴随符号对称性从森林型 $U$ 推广到含圈 $U$ 或给类外 no-go；"
             "③ 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
             "④ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$ 与边集森林到顶点集伪森林的口径转换恒等式。")
KILL_NEW = ("补充判死（R2360-A）：禁止用对角 $2$-jet 顶点扰动由主矩阵产生四个生成函数"
             "（$\\beta_0$ 必带分母 $a_0-a_1+b_0-b_1+c_0-c_1$，除法余式 $14$ 项非零）；"
             "禁止把 R2359-A 的对称矩阵零命中读作 Cauchy–Binet 平方结构判死（伴随转置乘积全非负）；"
             "禁止把伴随符号对称性外推到含圈 $U$；禁止把 Plücker 候选恒等式当已证。")
ERRATUM = ("勘误（R2360-A(i)）：R2359-A(iii) 的「故 $\\mathrm{adj}\\mathcal A_U$ 不对称，Cauchy–Binet "
           "平方结构不可用」与 R2359-A 的 KILL 行「禁止用对称主矩阵的 Cauchy–Binet 平方和证 $S\\succeq0$」"
           "收紧为：对称主矩阵确实不存在，但非对称情形下 $(\\mathrm{adj}\\mathcal A)_{ij}(\\mathrm{adj}\\mathcal A)_{ji}"
           "\\succeq_{\\rm coeff}0$ 在四个森林型拓扑上成立，故一般形式的平方和路线仍开放；"
           "被判死的只是对角 $2$-jet 提升（R2360-A(ii)）。")
REVIEW_NEW = r"""
R2360 弧审稿结论（顶刊审稿人）：在一个非对称、伴随本身含负系数的矩阵上发现 $(\mathrm{adj}\mathcal A)_{ij}(\mathrm{adj}\mathcal A)_{ji}\succeq_{\rm coeff}0$，并同步给出对角 $2$-jet 提升的精确除法余式 no-go，是本弧两项可复核的硬结果；把 R2359-A 过强的「平方路线封死」当场补正，也符合本课题的自我纠错纪律。硬伤三条：其一，(i) 只在四个森林型拓扑上验，且 $\mathcal A_U$ 只复现五计数中的 $g$ 分量，平方结构与 $\det M_U$ 之间仍缺 Plücker 恒等式；其二，(ii) 的 no-go 是单边基例，排除的是对角多项式提升，秩一提升未触及，故「入口移到秩一」仍是猜想；其三，$(U)$ 侧连续十三弧无新不等式，P1a 无变化。升档路径：下弧必须显式构造秩一 $2$-jet 并逐项对撞四个生成函数，或证明该提升亦不存在以整体判死主矩阵路线；同时启动 theta 图 $\mathrm{LS}$，不得让 $(U)$ 侧继续空转。改进以通过本审查为准，不以 $30$ 个矩阵元对全绿为准。
"""

EXTRA = [
    ('故 $\\mathrm{adj}\\mathcal A_U$ 不对称，Cauchy–Binet 的 '
     '$\\sum_{i,j}(\\mathrm{adj}\\mathcal A)_{ij}^2b_jc_i$ 平方结构不可用。',
     '故 $\\mathrm{adj}\\mathcal A_U$ 不对称，对称写法不可用；R2360-A(i) 补正为 '
     '$(\\mathrm{adj}\\mathcal A)_{ij}(\\mathrm{adj}\\mathcal A)_{ji}\\succeq_{\\rm coeff}0$，'
     '一般形式的平方结构仍存活。'),
    ('禁止用对称主矩阵的 Cauchy–Binet 平方和证 $S\\succeq0$'
     '（$152$ 个 ansatz 中 $0$ 个对称命中）；',
     '禁止把对称主矩阵当已存在（$152$ 个 ansatz 中 $0$ 个对称命中），'
     '但 R2360-A(i) 已证非对称情形下伴随转置乘积全非负，故 Cauchy–Binet 平方和未判死；'),
    ('## 12 当前状态、依赖地图与下一步',
     ERRATUM + '\n\n## 12 当前状态、依赖地图与下一步'),
]


def main():
    for name, blk in [('R', R_BLOCK), ('S00', S00), ('QUEUE', QUEUE_NEW),
                      ('KILL', KILL_NEW), ('REVIEW', REVIEW_NEW),
                      ('ERR', ERRATUM)]:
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

    anchor = '(Δ行 +13, ΔB +5544)'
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

    for old, new in EXTRA:
        assert src.count(old) == 1, (old[:70], src.count(old))
        src = src.replace(old, new, 1)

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
    assert chk.count('@@DIFF@@') == 0 and chk.count('R2360-A') >= 2
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))
    return diff


if __name__ == '__main__':
    main()
