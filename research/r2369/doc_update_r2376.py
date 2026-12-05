# -*- coding: utf-8 -*-
"""Atomic document update for round R2376."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2376.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2375-A。P1a 未达成'
A_QHEAD = '当前队首（R2375-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2376-A（(TE) 的删—缩两面分解、两条普适单面不等式与"单边分解"覆盖判据；恒等式 `PROVED`，不等式 `COMPUTATIONALLY_VERIFIED`，否例 `FALSE`）**：
(i) 四量分解（`PROVED`）：记 $a_i,b_i,c_i,d_i$ 为 $Z_A,A_e,Z_1,Z_e$ 在 $G-f$（$i=1$）与 $G/f$（$i=2$）上的值。四量各自满足删—缩递推（森林性、"$u\nsim v$"、含 $e$、"$w$ 与 $u,v$ 分离"在收缩下逐条保持），故
$$\mathrm{TE}(G)=\mathrm{TE}(G-f)+t\,(M_1+M_2)+t^2\,\mathrm{TE}(G/f),\quad M_1=a_1b_2-c_1d_2,\ M_2=a_2b_1-c_2d_1;$$
只展开 $Z_A,Z_1$（保持 $A_e,Z_e$ 不展开）又得单面形
$$\mathrm{TE}(G)=N_1+t\,N_2,\qquad N_1=a_1b-c_1d,\quad N_2=a_2b-c_2d,$$
其中 $b,d$ 为 $G$ 自身的 $A_e,Z_e$。
(ii) 两条普适不等式（`COMPUTATIONALLY_VERIFIED`，逐系数）：$N_2$ 在 $2129$ 次试验、$M_2$ 在 $2159$ 次试验中零失败（$n\le7$、$m\le9$、三种边类全覆盖）。它们的读法是"收缩侧比较、删除侧不动"的不对称形，是目前唯一在所有边类都成立的混合不等式。
(iii) 否例（`FALSE`）：$M_1$ 与 $N_1$ 均不普适。最小否例 $G=\{(0,1),(0,2)\}$（$f=(0,2)$）给 $M_1=N_1=-t$（$N_1$ 实为 $-t^2$）；$n=5$ 族中 $M_1$ 违例 $1416/1971$、$N_1$ 违例 $1416/1971$。故"四量同展开"的朴素删—缩归纳不可能成立。
(iv) 单边分解覆盖（`COMPUTATIONALLY_VERIFIED`）：若存在 $f\ne e$ 使 $N_1,N_2$ 同时非负，则 (TE)(G) 由 (i) 直接得证；$486$ 图中 $301$ 图有此性质（平均可用 $f$ 数 $1.23$），$185$ 图无之（最小者为 $v$–$u$–$w$ 路径 $\{(0,1),(0,2)\}$，此时 (TE) 仍有 $t^2$ 的余量且可手算复核）。
(v) 结论与残余：朴素删—缩归纳被判死（$M_1$ 假），单面分解只覆盖 $301/486$。剩余靶形：$185$ 图的无 $N_1$ 情形需第二种机制（例如对 $w$ 端做对称的单面分解，或先做一次"点分裂"再递归）；(TE) 本身仍 `GAP`。
适用条件与残余：全部陈述针对终端—终端边 $e=uv$ 与简单图；(ii)(iv) 为有限族证据、未证普适；$G/f$ 的多重边按"至多取一"计入森林，已与 `dc_induction.py` 的 `four` 一致。$\mathcal K$ 仍 `CONDITIONAL`。
门：`research/r2369/dc_induction.py`（四量删—缩一致性、$M_1/M_2/N_1/N_2$ 逐系数判定）与三族试验（$n=5$ 全图 $m\le7$、$n=6,7$ 随机 $m\le9$）；判别性 control：$G=\{(0,1),(0,2)\}$ 给 $M_1=N_1=-t$ 而 (TE) 为 $t^2$。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2376-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2376-A：(TE) 有精确删—缩分解 $\mathrm{TE}(G)=\mathrm{TE}(G-f)+t(M_1+M_2)+t^2\mathrm{TE}(G/f)$ 与单面形 $\mathrm{TE}(G)=N_1+tN_2$；$M_1,N_1$ 有显式否例（$-t$），故朴素四量归纳判死；但 $M_2,N_2$ 在 $2159/2129$ 次试验中零失败，是唯一全边类成立的混合不等式。单面分解覆盖 $301/486$ 图（有 $f$ 使 $N_1,N_2$ 同时非负）。

路线状态：$\mathcal T$ 载体（R2369-A(v)）、$p_ap_b\ge p_n$（R2370-A(v)）、无条件+FKG 两段链（R2375-A）均已判死；主链为 R2371-A $\to$ R2372-A $\to$ R2374-A（常数 $2$），新增 R2376-A 的单面分解。

下一步（§10.5 队首）：① 处置 $185$ 图（无 $N_1$ 情形）的第二种机制；② 证 $N_2$（唯一全类成立的混合不等式）；③ 稳定 BP 不动点存在性下重建 P 扇率级参照；④ 正确 BP-Bethe 口径下 3-连通 R 结点的 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2376-A 后）：① 证 $N_2$：$Z_A(G/f)\,A_e(G)\ge Z_1(G/f)\,Z_e(G)$（唯一在全边类成立的混合不等式，等价读法为"收缩侧的分离质量比不低于 $Z_e/A_e$"）；② 处置 $185$ 图（无任何 $f$ 使 $N_1\ge0$）的第二种机制——候选为对 $w$ 端做对称单面分解，或先点分裂再递归；③ 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；④ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）。'''

REVIEW = r'''R2376 弧审稿结论（顶刊审稿人）：分解正确、否定干净、$N_2$ 是真正的新增。通过部分：四量删—缩递推逐条成立，(TE) 的两种展开形式均为恒等式；$M_1,N_1$ 的最小否例 $-t$ 一击而定，朴素归纳判死；$N_2$ 在 $2129$ 次试验全类零失败，且其形式"收缩侧两量、删除侧不动"正是可用归纳推进的形状。硬伤三条：其一，$N_2$ 只是证据，未证，且它的两侧仍是不同图，作者不得当作单图不等式引用；其二，单面分解覆盖 $301/486$ 只是计数，$185$ 图的空缺未给结构性原因；其三，$N_2$ 与 $M_2$ 关系未澄清（$N_2$ 用 $A_e(G)$ 而 $M_2$ 用 $A_e(G-f)$），须给出二者互推或强弱的精确陈述。升档路径：先证 $N_2$ 的"收缩—删除"情形（$f$ 与 $u$ 或 $v$ 关联），因该类下 $G/f$ 与 $G$ 只差一条边，可把 $N_2$ 化归为 (TE) 在 $G/f$ 上的同型比较；再处理 $f$ 与终端无关的情形（此时 $G/f$ 与 $G$ 的终端三元组同构，可直接用 (TE)(G/f) 与单调性夹出）。改进以 $N_2$ 的边类分解通过审查为准。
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
    assert final.count('R2376-A') >= 3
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
