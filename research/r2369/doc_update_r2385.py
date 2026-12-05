# -*- coding: utf-8 -*-
"""Atomic document update for round R2385."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2385.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2384-A。P1a 未达成'
A_QHEAD = '当前队首（R2384-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2385-A（逐边导数的单收缩闭式：\Phi' 化为 (G, G/e) 的对偶交叉和；`PROVED`）**：
(i) 闭式（新，`PROVED`）：对**任意**边 $e$（终端或非终端），把"含 $e$ 的森林"与 $G/e$ 的森林按 $F\mapsto F/e$ 双射、权 $t^{\vert F\vert-1}$、且类条件经收缩保持，得
$$\partial_e\Phi=Z_A(G/e)Z_B(G)+Z_A(G)Z_B(G/e)-Z_1(G/e)Z(G)-Z_1(G)Z(G/e),$$
其中 $Z_\pi(G/e)$ 的 $\pi$ 在收缩图上计算（终端不变）。
(ii) 一致性（`PROVED`）：$e=uv$ 或 $vw$ 时收缩把类条件 $A$ 或 $B$ 变成空（$z\nsim z$），故相应 $Z_\pi(G/e)=0$，公式自动退回 R2381-A 的恒零；$e=uw$ 时化为 R2382-A/R2383-A 的 $Z_1(G-uw)(Z_n+2Z_c)$；$e$ 非终端时四项全在。
(iii) 归约（`PROVED`）：$\Phi'=\sum_{e\ \text{非终端}}\big[Z_A(G/e)Z_B(G)+Z_A(G)Z_B(G/e)-Z_1(G/e)Z(G)-Z_1(G)Z(G/e)\big]$（终端边项全消失）。即 $\Phi'$ 是"原图 × 收缩图"的对偶交叉和，形状与 R2341-A 的 $Q$-复合律同族，可逐条边按该复合律并入。
(iv) 门（`COMPUTATIONALLY_VERIFIED`）：$n=5$、$E=\{(0,3),(1,3),(2,4),(3,4),(0,4)\}$、$e=(3,4)$ 上闭式与直接逐边导数逐项相等（差 $0$），直接值为 $t^2(t+1)(16t^2+13t+3)$；$K_3,K_4$ 的终端边退化由 (ii) 复核。
适用条件与残余：(i) 需要 $e\in E$；(iii) 的求和非负仍未证，但它已不含"第二副本"的全局比较，只在原图与它的单次收缩之间。(ii) 的"空类"读法要求把合并后的同一顶点视为不相连，属约定而非新事实。$\mathcal K$ 仍 `CONDITIONAL`，P1a 未达成。
门：`research/r2369/per_edge_gap.py` 与 `u_gram_psd.class_polys`；一例逐项对撞、$K_3/K_4$ 复核。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2385-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2385-A：逐边导数有单收缩闭式 $\partial_e\Phi=Z_A(G/e)Z_B(G)+Z_A(G)Z_B(G/e)-Z_1(G/e)Z(G)-Z_1(G)Z(G/e)$；终端边因收缩使类变空而退化为 R2381-A/R2382-A 的已知形，故 $\Phi'$ 只剩非终端边的"原图 × 收缩图"对偶交叉和。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均判死；现存资产：内部边账本（R2384-A）、单收缩闭式（本 R）、R2377-A 两条单面不等式、R2374-A 常数 $2$。

下一步（§10.5 队首）：① 用 R2341-A 的 $Q$-复合律把非终端边的对偶交叉和写成显式非负形；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2385-A 后）：① 非终端边对偶交叉和 $\sum_e[Z_A(G/e)Z_B(G)+Z_A(G)Z_B(G/e)-Z_1(G/e)Z(G)-Z_1(G)Z(G/e)]\ge0$——用 R2341-A 的 $Q$-复合律逐边并入（每步只涉及原图与单次收缩），允许项间相消；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）。'''

REVIEW = r'''R2385 弧审稿结论（顶刊审稿人）：闭式正确、退化读法自洽、归约有效。通过部分：单一闭式统一了此前三种情形（$uv/vw$ 恒零、$uw$ 显号、非终端四项），并用"收缩使类变空"这一条约定解释了三者的差别——这是本弧第一次用一个公式覆盖全部边类；归约后的表达式只含原图与其单次收缩，规模上比两副本比较小一档。硬伤两条：其一，"$z\nsim z$ 视为不相连"是约定，作者须在正文标明它只是形式化收缩后类条件的退化，不是新的图论事实；其二，闭式里 $G$ 与 $G/e$ 的类量混用，若下游要用 R2341-A 的复合律，必须先确认复合律对"一侧收缩"的端口口径成立（该律原文是对两个独立因子族）。升档路径：把 $\sum_e$ 中的 $Z_B(G)$、$Z(G)$ 提出公因子，得到 $\Phi'=Z_B(G)\sum_eZ_A(G/e)+\ldots$ 的形式，再把每个 $Z_A(G/e)$ 按 R2331-A 的单边基例处理；若提出公因子后每项为显号非负，则 $\Phi'\ge0$ 即得。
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
    assert final.count('R2385-A') >= 3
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
