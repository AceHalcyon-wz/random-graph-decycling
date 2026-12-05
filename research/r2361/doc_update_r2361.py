# -*- coding: utf-8 -*-
"""Atomic in-place update for R2361-A."""
import io
import os
import shutil

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC = os.path.join(BASE, '随机图去环数.md')
BAK = os.path.join(BASE, 'logs', 'backups', 'backup_R2361_随机图去环数.md')

A00 = '### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）'
A01 = '### 0.1 对象与目标'
A103 = '### 10.3 缺口总表（GAP）'
A12 = '## 12 当前状态、依赖地图与下一步'

R_BLOCK = r"""
**R2361-A（单边基例的精确 $2$-jet Plücker 证书、局部扰动配方在 $5$ 个森林上的形式化 no-go；基例 `PROVED`，一般 $U$ `GAP`）**：
探针头：$\mathcal G$ 为 R2360-A(ii) 对角 $2$-jet no-go 后「平方路线是否仍开放」；发明对象为 $z$-无关的秩二扰动矩阵 $B,C$ 与 $\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)$；量词为六个独立符号重数的单边基例加 $6$ 个森林型拓扑（$n\le5$）；定义域 $\mathbb N[t,z_e,a_v,b_v,c_v]$；状态 `PROOF_CANDIDATE` 判为基例 `PROVED`、推广 `GAP`。$\mathcal P_1$ 为 Plücker 恒等式与整除，$\mathcal P_2$ 为局部扰动配方的推广。三问齐备；逐字替换：把「对角扰动」逐字换成「秩二 $z$-无关扰动」。对象源 $\geq5$：$\mathrm{adj}\mathcal A$、全 minors、$2$-jet 行列式、Plücker 关系、边局部超额 $\Delta_e$；$\geq3$ 族为单边 $E_1$、$P_2,P_3,K_{1,3}$ 共享重数、$T_5,S_5$ 独立整数重数；最不像两族为 $E_1$ 的 $2\times2$ 扰动与 $S_5$ 的 $5\times5$ 局部扰动。L1 恒等式与整除在整系数多项式环；L2 基例由符号残差 $0$ 承担、推广门只报精确计算；L3 不把 $6$ 例零负当定理。
(i) 单边精确 Plücker 证书（`PROVED`）：取 $u_v=a_v(b_v+c_v)t^2$、$v_v=c_v(a_v+b_v)t^2$、$\Delta^u=u_{01}-u_0-u_1$、$\Delta^v=v_{01}-v_0-v_1$，令 $B=\begin{pmatrix}u_0&-\Delta^u\\0&u_1\end{pmatrix}$、$C=\begin{pmatrix}v_0&-\Delta^v\\0&v_1\end{pmatrix}$，则 $\mathrm{tr}(\mathrm{adj}\mathcal A\,B)=U_U$、$\mathrm{tr}(\mathrm{adj}\mathcal A\,C)=V_U$ 逐项精确；$\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)$ 有 $242$ 个单项、零负、最小系数 $1$；$G_U=\det\mathcal A$ **整除** $\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)-\det M_U$（余式 $0$），故 $\det M_U=\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)-G_U\,\mathrm{tr}(\mathrm{adj}\mathcal A\,D)$ 成立，$D$ 的迹为显式多项式商；$\det M_U$ 有 $178$ 个单项零负。R2360-A(ii) 的对角 no-go 只排除对角提升，秩二提升把平方路线重新打开。
(ii) 局部扰动配方 no-go（`PROVED` 于该配方）：把 (i) 推广为 $B=\mathrm{diag}(u_v)-\sum_e\Delta^u_eE_{i\to j}$、$C$ 同型，在 $P_2,P_3,K_{1,3},T_5,S_5$ 上 $\mathrm{tr}(\mathrm{adj}\mathcal A\,B)=U_U$ 与 $\mathrm{tr}(\mathrm{adj}\mathcal A\,C)=V_U$ 全部失败（$5/5$），整除亦失败；原因是块级 $u_B,v_B$ 对顶点数据为二次型，长度 $\geq2$ 的合并产生三点以上超额，边局部项无法承载。
(iii) 稳健正面事实（`COMPUTATIONALLY_VERIFIED`）：$6$ 个森林型拓扑上 $\det\mathcal A_U=G_U$ 残差 $0$（把 R2359-A(i) 推到 $n=5$ 与独立整数重数），$\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)$ 与 $\det M_U$ 均零负系数；故伴随平方结构不依赖 $B,C$ 是否正确匹配四个分量。
适用条件：(i) 只在单边基例；(ii) 只判死边局部配方，非局部 $z$-无关扰动未排除；(iii) 为 $6$ 例精确门。$\mathrm{tr}(\mathrm{adj}\mathcal A\,D)$ 的符号未定，故 $S\succeq0$ 仍无纸面证明，$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2361/twojet_plucker.py`、`twojet_general.py` 与两个落盘 JSON；$1$ 个基例四个恒等式残差 $0$、$242$ 项零负、$178$ 项零负、整除余式 $0$；$6$ 个拓扑 $6/6$ 的 $\det\mathcal A_U=G_U$、$5/5$ 局部配方失败、$6/6$ 伴随平方零负。
@@DIFF@@
"""

S00 = r"""### 0.0 当前前线（唯一状态块；每轮原位更新，不另设文件）

最新 R = R2361-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2361-A 在单边基例给出精确 $2$-jet Plücker 证书：$z$-无关秩二扰动 $B,C$ 满足 $\mathrm{tr}(\mathrm{adj}\mathcal A\,B)=U_U$、$\mathrm{tr}(\mathrm{adj}\mathcal A\,C)=V_U$，$\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)$ 有 $242$ 项零负，$G_U$ 整除其与 $\det M_U$ 之差（余式 $0$），故 R2360-A(ii) 的对角 no-go 不封死平方路线。同时给局部配方 no-go：$P_2,P_3,K_{1,3},T_5,S_5$ 上边局部边超额扰动 $5/5$ 失败，而 $\det\mathcal A_U=G_U$ 与伴随平方零负在 $6/6$ 个森林型拓扑成立（$n\le5$）。

结论：平方结构稳健，四个分量的匹配必须非局部；剩余义务是构造非局部 $z$-无关扰动并控制 $\mathrm{tr}(\mathrm{adj}\mathcal A\,D)$ 的符号，以及把整条链从 determinant 坐标接到 Kahn 与率级 $(U)$。

下一步（§10.5 队首，R2361-A 后）：① 在 $P_2$ 上解非局部 $z$-无关 $2$-jet 扰动并判定 $\mathrm{tr}(\mathrm{adj}\mathcal A\,B\,\mathrm{adj}\mathcal A\,C)-G_U\mathrm{tr}(\mathrm{adj}\mathcal A\,D)\succeq_{\rm coeff}0$；② 在 theta 图上写 $\mathrm{LS}$ 的有限闭式并检验相消指数 $\ge\log c$；③ 固定族判根化税相消 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ 边集森林到顶点集伪森林的口径转换恒等式；⑤ 若非局部扰动仍失败则整体判死主矩阵路线。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。
"""

QUEUE_NEW = ("当前队首（2026-11-07 轮末，R2361-A 后）：① 在 $P_2$ 上解非局部 $z$-无关 $2$-jet 扰动并判定 "
             "$\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,B\\,\\mathrm{adj}\\mathcal A\\,C)"
             "-G_U\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,D)\\succeq_{\\rm coeff}0$；"
             "② 在 theta 图上写 $\\mathrm{LS}$ 的有限闭式并检验相消指数 $\\ge\\log c$；"
             "③ 固定族判根化税相消 $\\tilde F_B-F_B\\equiv\\sigma_B(\\beta)$；"
             "④ 边集森林到顶点集伪森林的口径转换恒等式；"
             "⑤ 若非局部扰动仍失败则整体判死主矩阵路线。")
KILL_NEW = ("补充判死（R2361-A）：禁止用边局部扰动 $B=\\mathrm{diag}(u_v)-\\sum_e\\Delta_eE_{i\\to j}$ "
             "由主矩阵产生 $U_U,V_U$（$P_2,P_3,K_{1,3},T_5,S_5$ 上 $5/5$ 失败）；"
             "禁止把 $6$ 个森林型拓扑的伴随平方零负读作 $S\\succeq0$ 已证；"
             "禁止把单边基例的整除与 $242$ 项零负外推到一般 $U$；"
             "禁止把 $\\mathrm{tr}(\\mathrm{adj}\\mathcal A\\,D)$ 的符号当已知。")
REVIEW_NEW = r"""
R2361 弧审稿结论（顶刊审稿人）：单边基例的精确 $2$-jet Plücker 证书是本弧最有价值的产物——显式 $z$-无关秩二扰动、$242$ 项零负的伴随平方、$G_U$ 整除余式 $0$，把 R2360-A(ii) 的对角 no-go 精确化为「只排除对角提升」，是连续两轮自我纠错的正面结果；局部配方在 $5$ 个森林上失败、而 $\det\mathcal A_U=G_U$ 与伴随平方在 $6$ 个拓扑（含 $n=5$）全部成立，也把「平方结构稳健、分量匹配非局部」定位得很干净。硬伤三条：其一，(i) 仍是单边基例，$\mathrm{tr}(\mathrm{adj}\mathcal A\,D)$ 的符号未定，故并未给出 $\det M_U\succeq0$ 的新证明（该结论早已由 R2354-A 的系数证书给出）；其二，(ii) 只判死一种边局部配方，非局部扰动的存在性完全未决，队首①可能只是把困难平移；其三，$(U)$ 侧连续十四弧无新不等式，P1a 状态无变化。升档路径：下弧必须在 $P_2$ 上完成非局部扰动的存在性判定并给出 $\mathrm{tr}(\mathrm{adj}\mathcal A\,D)$ 的符号证书，否则正式判死主矩阵路线；同时无条件启动 theta 图 $\mathrm{LS}$ 闭式，不得让 $(U)$ 侧继续空转。改进以通过本审查为准，不以 $242$ 项门全绿为准。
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

    anchor = '(Δ行 +14, ΔB +5647)'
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
    assert chk.count('@@DIFF@@') == 0 and chk.count('R2361-A') >= 2
    assert '\r' not in chk and '\t' not in chk and '|' not in chk
    assert all(ln.count('$') % 2 == 0 for ln in chk.split('\n'))
    print('diff', diff, 'lines', n0, '->', chk.count('\n'),
          'bytes', b0, '->', len(chk.encode('utf-8')))


if __name__ == '__main__':
    main()
