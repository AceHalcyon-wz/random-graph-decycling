# -*- coding: utf-8 -*-
"""Atomic document update for round R2384."""
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BACK = r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2384.md'

A_RBLOCK = '### 2.5 三枚障碍与同源核'
A_001 = '### 0.1 对象与目标'
A_STATUS = '最新 R = R2383-A。P1a 未达成'
A_QHEAD = '当前队首（R2383-A 后）'
A_12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R2384-A（三元组内部边八情形的穷尽账本：$\Phi'$ 的内部贡献全部闭合；内部 `PROVED`，非终端边证据 `COMPUTATIONALLY_VERIFIED`）**：
(i) 内部边穷尽（`PROVED`）：三元组 $(u,v,w)$ 的内部边为 $uv,vw,uw$，按存在与否有 $8$ 种情形。由 R2381-A，$\Phi$ 与 $uv,vw$ 的权无关（二者存在时导数为 $0$，不存在时无该项）；由 R2383-A，$uw$ 存在时 $\partial_{uw}\Phi=Z_1(G-uw)(Z_n+2Z_c)\succeq_{\rm coeff}0$，不存在时无该项。故 $\Phi'$ 的内部贡献在**全部八情形**下或为 $0$、或为上述显号非负式，内部部分完全闭合。
(ii) 剩余义务（`PROVED`-归约）：$\Phi'=\partial_{uw}\Phi+\sum_{e\ \text{非终端}}\partial_e\Phi$，且 $\Phi(0)=0$；故 $\mathcal K$ 被归约为"非终端边导数之和 $\ge0$"（比"逐项非负"弱）。这是本弧把 $\mathcal K$ 压到的最终形状：内部三项已解，只剩一个**总和**义务。
(iii) 证据（`COMPUTATIONALLY_VERIFIED`）：$n=6..8$ 上 $Z(G/uw)=Z_n+Z_a+Z_b$ 与 $\partial_{uw}\Phi=Z_1(G-uw)(Z_n+2Z_c)$ 零失配（$8$ 例，系数级）；非终端边导数在三例上均为正系数多项式，其中一例完全分解为 $t(2t+1)(9t+2)(5t^2+4t+1)$，另一例为 $t^2(t+1)(16t^2+13t+3)$。
(iv) 建议靶形：先证"恰含一条非终端边"时的显式和（接 R2331-A 的单边基例机器），再用 R2341-A 的 $Q$-复合律逐条加边；目标只需总和非负，允许项间相消，不要求逐项证书。
适用条件与残余：(i)(ii) 对一切简单图与 $t>0$ 成立；(iii) 为有限族证据；(iv) 是路线建议、未执行。$\mathcal K$ 仍 `CONDITIONAL`，$(U)$ 未动，P1a 未达成。
门：`research/r2369/per_edge_gap.py`、`u_gram_psd.class_polys`、`dc_induction.is_forest`；$8$ 例大图核对与 $3$ 例因子分解；判别性 control：$K_3$ 内部三边（$\partial_{uv}=\partial_{vw}=0$、$\partial_{uw}=1+2t$）与 $K_4$（$\partial_{uw}=(1+3t)(1+5t+8t^2)$）。
(Δ行 +{DL}, ΔB +{DB})
'''

STATUS = r'''最新 R = R2384-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2384-A：三元组内部边的八种情形下 $\Phi'$ 的内部贡献全部闭合（$uv,vw$ 恒零；$uw$ 存在时 $=Z_1(G-uw)(Z_n+2Z_c)\succeq0$）。$\mathcal K$ 被压到唯一形状：$\Phi'=\partial_{uw}\Phi+\sum_{\text{非终端}}\partial_e\Phi$ 且只需总和 $\ge0$（$\Phi(0)=0$）。

路线状态：$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架均判死；现存正面资产：内部边账本（本 R）、R2377-A 两条单面不等式、R2374-A 常数 $2$。

下一步（§10.5 队首）：① 非终端边导数和（先做单条非终端边显式和，再按 R2341-A 复合律加边；只需总和非负）；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2384-A 后）：① 非终端边导数和 $\sum_e\partial_e\Phi\ge0$：先对"恰含一条非终端边"的图给出显式和（R2331-A 基例机器），再按 R2341-A 的 $Q$-复合律逐条加边；因目标只需总和非负，允许项间相消；② 在稳定 BP 不动点存在性下重建 P 扇率级参照，并以恒等式而非估计判 $\tilde F_B-F_B\equiv\sigma_B(\beta)$；③ 于正确 BP-Bethe 口径在 3-连通 R 结点给 $\mathrm{LS}_R$ 显号证书（R1725-E）。内部边八情形已闭合，不再作为目标。'''

REVIEW = r'''R2384 弧审稿结论（顶刊审稿人）：八情形账本完整、归约正确。通过部分：把 $\Phi'$ 拆成"内部（已闭合）+ 非终端"，并把 $\mathcal K$ 压到"一个总和义务"，是路线图上第一次把 $\mathcal K$ 的剩余自由度限定到单一类型边；这同时解释了为什么此前的系数级证书都可重排到内部边（它们实际只用了 $Z_1,Z_n,Z_c$）。硬伤两条：其一，"总和非负"比"逐项非负"弱，但现有工具（R2331-A/R2341-A）都是逐项构造，作者须说明如何从逐项退到总和而不丢失信息；其二，(iii) 的 $8$ 例样本过小，且全部 $m\le10$，不得据此推断大图。升档路径：先在"一条非终端边 + 其余边全接终端"的图上做显式和，若得到 $\sum\vert\cdot\vert^2$ 形态，再把多余非终端边按 R2341-A 的复合律并入；若某步复合产生负项，则把该项与相邻项配对，验证配对后非负（配对不必逐项）。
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
    assert final.count('R2384-A') >= 3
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
