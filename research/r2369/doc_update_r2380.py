# -*- coding: utf-8 -*-
"""Atomic document update for round R2380."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2380.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2379-A。P1a 未达成'
A_QHEAD = '当前队首（R2379-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2380-A（终端边 (TE) 在森林族上恒等为零：精确相消定理与两情形证明；`PROVED`）**：
(i) 定理（新，`PROVED`）：设 $G$ 为森林、$e=uv$ 为终端边，则
$$Z_{u\nsim v}(G)\,A_e(G)-Z_1(G)\,Z_e(G)\equiv0$$
作为 $t$ 的多项式恒等于 $0$（不是不等式）。
(ii) 证明要点（两情形，穷尽）：森林中 $e$ 是 $u$–$v$ 的唯一路径，故 $u\nsim_Fv\iff e\notin F$，于是 $Z_A=\sum_{F\not\ni e}t^{\vert F\vert}$。三终端的中位点必落在 $P_{uv}=\{e\}$ 上，故只有 $m=u$ 与 $m=v$ 两情形。以 $m=u$ 为例（此时 $u\in P_{vw}$，$P_{vw}=\{e\}\cup P_{uw}$）：$Z_1$ 的条件"三分离"化为"$e\notin F$ 且 $P_{uw}\not\subseteq F$"（因 $e\notin F$ 使 $P_{vw}\subseteq F$ 自动失败）；$A_e$ 的条件"含 $e$ 且 $w$ 与 $u,v$ 分离"化为"$e\in F$ 且 $P_{uw}\not\subseteq F$"；经 $F\mapsto F\setminus\{e\}$ 双射（权比 $t$）后 $P_{uw}\not\subseteq F$ 不变（$e\notin P_{uw}$），故 $Z_1=\sum_{F\not\ni e,P_{uw}\not\subseteq F}t^{\vert F\vert}$、$A_e=t\sum_{F\not\ni e,P_{uw}\not\subseteq F}t^{\vert F\vert}$、$Z_e=t\sum_{F\not\ni e}t^{\vert F\vert}$，四项之积两边相等。$m=v$ 对称。
(iii) 推论（`PROVED`）：终端边的 (TE) 在森林族上是等式，故 (TE) 的全部余量来自环；这也给出任何删—缩归纳的树基线都自动满足（R2378-A 的归纳障碍只在 $M_1/N_1$，不在基线）。
(iv) 度量含义：森林族上 R2374-A 的常数 $2$ 界与 R2377-A 的两条单面不等式全部退化为等式链，故这三者都不能在树上提供分离；任何依赖"正余量"的论证必须先排除树族退化（与 R2378-A 的 $P_4$ 控制一致）。
适用条件与残余：仅森林；一般图（含环）的 (TE) 仍 `GAP`；证明用到"森林中路径唯一"与"$e$ 为单边"，多重边与环上均不成立（$K_3$ 已给 $t+t^2>0$）。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/dc_induction.py` 的 `four` 与手算六例；$26$ 棵随机标号树（$n=6..9$）上四项之积差恒为 $0$，sympy 展开比较；判别性 control：$K_3$ 给 $t+t^2\ne0$、$\Theta_2$ 给 $4t^4+8t^3+5t^2+t\ne0$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2380-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2380-A：证终端边 (TE) 在森林族上恒等于 $0$——森林中 $u\nsim v\iff e\notin F$，三终端中位点必在 $P_{uv}=\{e\}$ 上，故只有中位点为 $u$ 或 $v$ 两情形，各自经 $F\mapsto F\setminus\{e\}$ 双射后四项之积两边相等。故 (TE) 的余量全部来自环。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳（R2378-A）、Gram 骨架（R2379-A）均判死；现存正面资产：常数 $2$ 链搬移（R2374-A）、两条普适单面不等式（R2377-A）、森林族恒等相消（本 R）。

下一步（§10.5 队首）：① 把森林族的恒等相消提升为"环贡献"的精确分解（$T_c$ 写成树基线 $0$ 加环项显号和）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2380-A 后）：① 把森林族的恒等相消（(TE) 在树上 $=0$）提升为"环贡献"分解：对一般图把 $Z_AA_e-Z_1Z_e$ 写成"树基线（$0$）＋按圈秩分层的显式和"，并要求每层非负；这是目前唯一同时利用"树上等式"与"环上正量"的非归纳形态；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。'''

REVIEW = r'''R2380 弧审稿结论（顶刊审稿人）：定理成立、证明穷尽、推论正确。通过部分：这是本弧第一条**正**结果——(TE) 在森林族上恒等为零，且证明只用两条结构事实（森林中路径唯一、$e$ 为单边），两情形穷尽中位点位置；由此 (TE) 的全部内容被压缩为"环的贡献"，与 R2378-A 的归纳障碍（$M_1/N_1$ 假）在结构上互补：归纳在树上没有余量可用，故必须显式地把环贡献分离出来。硬伤两条：其一，定理只用 $Z_A=Z(G-e)$ 这类单边事实，不能推广到多重边或非终端边，作者须在正文标明适用域；其二，(iv) 说"依赖正余量的论证须先排除树族"，但并未给出任何"环贡献非负"的证据，故本弧不改变 (TE) 的 `GAP` 状态。升档路径：按圈秩 $\nu=m-n+c$ 分层，先算 $\nu=1$（单圈图）的 $Z_AA_e-Z_1Z_e$ 闭式（$K_3$ 与 $\Theta_2$ 已有：$t+t^2$ 与 $4t^4+8t^3+5t^2+t$），检验其是否可写成"圈上边集"的显号函数；若单圈层非负且闭式可控，再按"在树上加一条边"的删—缩归纳把层与层衔接。
'''
def build(s, dl, db):
    rblock = RBLOCK.replace('{DL}', str(dl)).replace('{DB}', str(db))
    i = s.index(A_RBLOCK)
    s = s[:i] + rblock + '\n' + s[i:]
    j = s.index(A_STATUS)
    k = s.index(A_001, j)
    s = s[:j] + STATUS + s[k:]
    j = s.index(A_QHEAD)
    k = s.index('\n', j)
    s = s[:j] + QHEAD + s[k:]
    j = s.index(A_12)
    s = s[:j] + REVIEW + '\n' + s[j:]
    return s

def main():
    raw = io.open(DOC, encoding='utf-8', newline='').read()
    old_lines = raw.count('\n')
    old_bytes = len(raw.encode('utf-8'))
    shutil.copy2(DOC, BACK)
    dl, db = 0, 0
    for _ in range(10):
        cand = build(raw, dl, db)
        ndl = cand.count('\n') - old_lines
        ndb = len(cand.encode('utf-8')) - old_bytes
        if (ndl, ndb) == (dl, db):
            break
        dl, db = ndl, ndb
    final = build(raw, dl, db)
    assert final.count('### 2.5 三枚障碍与同源核') == 1
    assert final.count('R2380-A') >= 3
    assert final.count('|') == raw.count('|')
    assert '\r' not in final and '\t' not in final
    for ln in (STATUS + QHEAD + REVIEW).split('\n'):
        assert ln.count('$') % 2 == 0, ln[:50]
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(final)
    print('OK lines', final.count('\n'), 'bytes', len(final.encode('utf-8')),
          'delta', final.count('\n') - old_lines, len(final.encode('utf-8')) - old_bytes)

if __name__ == '__main__':
    main()
