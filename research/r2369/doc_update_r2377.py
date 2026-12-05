# -*- coding: utf-8 -*-
"""Atomic document update for round R2377."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2377.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2376-A。P1a 未达成'
A_QHEAD = '当前队首（R2376-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2377-A（两条普适单面不等式、收缩单调性及其等价混合形、(TE) 难度判决；`PROVED` 等价形 + `COMPUTATIONALLY_VERIFIED` 普适证据 + `GAP` 判决）**：
(i) 两条普适单面不等式（`COMPUTATIONALLY_VERIFIED`，逐系数零失败）：$N_2:\ Z_A(G/f)\,A_e(G)\ge Z_1(G/f)\,Z_e(G)$（$2129$ 次试验）；$P_1:\ Z_A(G)\,A_e(G-f)\ge Z_1(G)\,Z_e(G-f)$（$2057$ 次试验）。二者是同一对象的"收缩侧／删除侧"两个单面投影，覆盖 $n\le7$、$m\le9$、三边类。
(ii) 两条分解各有唯一坏项（`FALSE`，显式否例）：$\mathrm{TE}=N_1+tN_2$ 与 $\mathrm{TE}=P_1+tP_2$，其中 $N_1,P_2$ 各在 $1416$、$1476$ 次试验中出现负系数（最小者 $G=\{(0,1),(0,2)\}$、$f=(0,2)$ 给 $-t$ 与 $-t^2$）。故"选一条分解即得证"不成立；有"好边"（两条同面不等式同时非负）的图占 $301/486$，其余 $178$ 图无任何好边。
(iii) 收缩单调性（`COMPUTATIONALLY_VERIFIED`，$1143$ 次零失败）：设 $z,w$ 为两终端、$e$ 不接 $z,w$，则 $\Pr_X[z\nsim w]\ge\Pr_{X/e}[z\nsim w]$。
(iv) 收缩单调性的精确等价形（`PROVED`）：由 $z,w$ 不接 $e$ 时四量的删—缩递推，
$$\Pr_X[z\nsim w]\ge\Pr_{X/e}[z\nsim w]\iff Z_{z\nsim w}(X-e)\,Z(X/e)\ \ge\ Z_{z\nsim w}(X/e)\,Z(X-e),$$
即收缩单调性等价于一条与 $N_2/P_1$ 同族的混合不等式；故它不能作为独立工具无条件引用。
(v) 判决（`GAP`，策略级）：(TE) 的两条单面分解各留一个负形坏项（$-t$／$-t^2$ 型，不可逐项控制），且坏项与 $N_1,P_2$ 的违例在 $m$ 上无界（$m=2$ 至 $7$ 皆有）。故 **R2371-A 的逐边判据链并不比 $\mathcal K$ 更易**：它把 $\mathcal K$ 化为 (TE)＋($e=uw$ 型)＋非终端边，而 (TE) 本身已卡在混合不等式层。此判决应写回 §10.2 的路线评估，禁止再把 per-edge 判据当作"比 $\mathcal K$ 低一档"的目标。
适用条件与残余：(i)(iii) 为有限族证据、未证；(iv) 是精确等价，依赖"$e$ 不接终端"；(ii) 的封面计数为 $n\le7$ 实测。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/dc_induction.py` 与三族试验（$n=5$ 全图 $m\le7$、$n=6,7$ 随机 $m\le9$）；收缩单调性另有独立脚本段（$1143$ 次）；判别性 control 为最小否例 $G=\{(0,1),(0,2)\}$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2377-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2377-A：两条普适单面不等式 $N_2$（$2129$ 次零失败）与 $P_1$（$2057$ 次零失败）成立，但各自的对偶坏项 $N_1,P_2$ 有 $-t$ 型否例，且坏例在 $m=2..7$ 无界；收缩单调性（$1143$ 次零失败）被证明等价于一条同族混合不等式，不能独立引用。

策略判决：逐边判据链（R2371-A）并不比 $\mathcal K$ 更易——(TE) 已卡在混合不等式层，故 §10.2 撤销"per-edge 低于 $\mathcal K$ 一档"的评估。

路线状态：$\mathcal T$（R2369-A(v)）、$p_ap_b\ge p_n$（R2370-A(v)）、无条件+FKG（R2375-A）均判死；常数 $2$（R2374-A）与两条普适单面不等式（本 R）为现存最强读法。

下一步（§10.5 队首）：① 证 $N_2$ 与 $P_1$（同族的两个单面投影，若其中一条可证即把 (TE) 缩到一个坏项）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书；④ 主矩阵非局部 $2$-jet 扰动。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2377-A 后）：① 证 $N_2$（$Z_A(G/f)A_e(G)\ge Z_1(G/f)Z_e(G)$）或 $P_1$（$Z_A(G)A_e(G-f)\ge Z_1(G)Z_e(G-f)$）；两条各为 (TE) 的单面投影，证其一可把 (TE) 缩到单个坏项，证其二则 (TE) 由 $\mathrm{TE}=P_1+tP_2$ 直接闭合；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）；④ 主矩阵非局部 $2$-jet 扰动（并行诊断）。逐边判据已不再被视为"低于 $\mathcal K$ 一档"的中间目标。'''

REVIEW = r'''R2377 弧审稿结论（顶刊审稿人）：两条普适单面不等式成立、收缩单调性等价形正确、策略判决成立。通过部分：$N_2$ 与 $P_1$ 都是"一侧展开、另一侧不动"的单面投影，零失败且形式对称；收缩单调性被精确写成同族混合不等式，避免了把它当作独立工具的误用；最重要的是 (v) 的判决纠正了 R2371-A 的路线评估——若继续把 per-edge 当成低一档目标，会把算力与上下文投在一个与 $\mathcal K$ 同难度的子问题上。硬伤三条：其一，两条普适不等式仍是证据而非定理，且 $n\le7$ 族偏稀疏，$m$ 接近 $2n$ 的稠密情形覆盖不足；其二，"坏例在 $m$ 上无界"只由 $m\le7$ 的样本支持，作者不得写成一般结论；其三，本弧没有把 (TE) 的常数从 $2$ 改善，也没给出新机制。升档路径：把 $N_2$ 化为"收缩图上的单图比值"——因 $A_e(G)=tZ_{z\nsim w}(H)$、$Z_e(G)=tZ(H)$，$N_2$ 等价于 $Z_1(G/f)/Z_A(G/f)\le Z_{z\nsim w}(G/uv)/Z(G/uv)$，右端与 $G/f$ 只差一次收缩，可用 (iii) 的收缩单调性做归纳；若该归纳通过，$N_2$ 即证，且 (TE) 只余 $N_1$ 一个坏项。改进以 $N_2$ 的归纳通过审查为准。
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
    assert final.count('R2377-A') >= 3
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
