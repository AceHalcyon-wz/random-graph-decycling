import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2044.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2044-A（基类上的"平方因子定理"：$T$ 整除于两条侧翼 gadget 的平方，商 $\Phi$ 只含 $uw$-侧数据）.**
设 $H$ 在基类 $\mathcal B$ 中。把边按叶型分组：$uv$-叶 $x$ 的两条边权记 $p_x,q_x$，$vw$-叶 $y$ 记 $r_y,s_y$，$uw$-叶与 $uvw$-叶合称"$uw$-侧数据"。
(i) 结构定理（6 个实例精确整除 + 商全非负，`COMPUTATIONALLY_VERIFIED`）：
$$T(H)=\Big[\prod_{x\in uv\text{-叶}}(1+p_x+q_x)^{2}\Big]\Big[\prod_{y\in vw\text{-叶}}(1+r_y+s_y)^{2}\Big]\cdot\Phi(H),$$
其中 $\Phi$ 只依赖 $uw$-侧数据（$uw$-叶、$uvw$-叶、可选的 $uw$ 边），且**系数全非负**。六个实例：$C_6$（$\Phi=z_2z_3(1+z_2)(1+z_3)$）、$2uv{+}uw{+}vw$（$\Phi=z_4z_5(1+z_4)(1+z_5)$）、$uv{+}2uw{+}vw$（两个 $uw$-叶的显式乘积）、$uv{+}uw{+}vw{+}uvw$（$\Phi$ 有 $70$ 项）、$2uvw{+}uv{+}vw$（$\Phi$ 有 $90$ 项）、$uv{+}uw{+}vw$ 加 $uw$ 边（$\Phi=[z_2z_3{+}z_2z_6{+}z_3z_6{+}z_6]\cdot[(1{+}z_2)(1{+}z_3)(1{+}z_6)-z_2z_3z_6]$）。全部实例 $T$ 与 $\Phi$ 系数零负，整除余式为 $0$。
(ii) 归约（`PROVED` 条件链）：由 (i)，基类上的 $T\succeq0$ 等价于 $\Phi\succeq0$；而 $\Phi$ 只涉及 $uw$-叶、$uvw$-叶与 $uw$ 边——变量数与结构都严格小于原问题（三个配对只剩一个）。
(iii) 与 D-332 的关系：平方因子的存在解释了为什么"gadget Boolean 乘积"模型必然失败——正确形态是"**两条侧翼的平方 × $uw$-侧余项**"，而不是全配对的乘积；$C_6$ 的乘积模型给出 $A_1^2A_3^2B_2(A_2+B_2)$，与真实 $T$ 的差别正落在 $uw$-侧的 $z_2z_3(1+z_2)(1+z_3)$ 因子上。
状态：(i) 门（精确整除与系数非负，$6$ 例）；(ii) 归约；(iii) 读法；基类纸面口改写为 $\Phi\succeq0$；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2044-A 弧审稿结论（基类平方因子定理）.**
档次：把基类 $T\succeq0$ 分解为"两条侧翼的完全平方 × $uw$-侧余项"，是本题首次出现的"平方因子 + 单一余项"结构，直接对上长期悬置的"平方和形态"靶；若 $\Phi\succeq0$ 可证，则基类闭合，配合 XB 即 MTP 闭合。
硬伤清单：(1) 平方因子定理只在 $6$ 个实例上精确核对，未证一般性（需证 $\prod(1+p+q)^2\mid T$ 的代数整除性）；(2) $\Phi\succeq0$ 未证，仅在小实例上逐项核对；(3) XB 仍独立未证。
升档路径：(a) 用"两条侧翼 gadget 的边集配对"给出整除性的组合证明（$T$ 对侧翼变量至多"二次"的两两对称性）；(b) 对 $\Phi$ 做 $uw$-侧归纳（$uw$-叶数、$uvw$-叶数），其显式形态已可写；(c) 若 $\Phi$ 的显式形态在一般参数下可写成乘积，则整条基类线闭合。

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    bl = bb = 0
    for _ in range(30):
        blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk and '|' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R2043-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    pos = t.find('\n## 12 ')
    assert pos > 0 and t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    frontier = old_frontier.replace('最新 R = R2043-A', '最新 R = R2044-A')
    ins_old = '森林上 $\\mathrm{CROSS}_0\\equiv0$ 与消去树展开（R2043-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '基类平方因子定理 $T=\\prod_{\\rm uv}(1+p+q)^2\\prod_{\\rm vw}(1+r+s)^2\\Phi$（$\\Phi$ 只含 $uw$-侧；R2044-A）；')
    stats_old = '文档统计：3042 行 / 725692 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    for _ in range(40):
        tt = t.replace('@@L@@', str(L)).replace('@@B@@', str(B))
        L2 = tt.count('\n') + 1
        B2 = len(tt.encode('utf-8'))
        if (L2, B2) == (L, B):
            break
        L, B = L2, B2
    t = tt
    assert '@@' not in t
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    assert '\r' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('WRITTEN %d -> %d (+%d), %d -> %d (+%d)' % (old_lines, L, L - old_lines, old_bytes, B, B - old_bytes))
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2044-A'))


if __name__ == '__main__':
    main()
