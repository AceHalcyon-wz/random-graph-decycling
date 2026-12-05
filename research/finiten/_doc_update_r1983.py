import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1983.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1983-A（单圈图的 $(BL)$ 全程闭式：$\Phi$ 只依赖 $e,f,g$ 是否在圈上，$(BL)$ 在该族无条件成立）.**

设 $H$ 单圈，圈长 $\ell$，$n$ 个顶点；对 $S\subseteq\{e,f,g\}$ 记 $m_S=\#(S\cap E(\text{圈}))$。当 $m_S<\ell$ 时
$$Z_{H/S}=(1+t)^{n-s}-t^{\ell-m_S}(1+t)^{n-s-(\ell-m_S)} ,\qquad s=\#S .$$
代入 R1981-A 的纯-$H$ 括号，$\Phi$ 只依赖 $e,f,g$ 的“是否在圈上”型（不依赖悬挂树的结构与位置）：
（a）$e,f$ 同为圈边（此时它们必在圈上相邻，即 $u,v,w$ 为圈上连续三点）且 $g$ 为树边：
$$\Phi=2\,t^{\ell-2}(1+t)^{2n-3-\ell};$$
（b）$e,f$ 同为圈边且 $g$ 为圈边（须 $\ell\ge4$，否则 $g=uw$ 退化）：
$$\Phi=t^{\ell-3}(1+t)^{2n-3-\ell}(1+2t);$$
（c）其余情形 $\Phi\equiv0$。

推论：$\Phi\succeq0$ 在整个单圈族上成立，故 $(BL)$（进而该族的 $\Delta\succeq0$ 路径）无条件；$n=\ell$ 的特例为 $t^{\ell-3}(1+t)^{\ell-3}(1+2t)$（情形 b）。机制：只有“承载相邻对 $(e,f)$ 的那个圈”贡献正性，悬挂树与其余位置只贡献恒零。

门：$\ell=3$–$6$、悬挂点数 $0$–$3$ 的随机单圈图 $286/286$ 与闭式逐位相等（含三种 $e,f,g$ 位置型）；点检 $C_5$ 全圈边与 $C_5+$悬挂边两例亦符。

状态：闭式与“单圈族 $(BL)$”`PROVED`。局限：多于一个圈时该位置分类失效（$\Phi$ 依赖圈的相对位置，随机样本给出不可约多项式），故本条不外推到 2-圈以上。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert '@@' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R1982-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1982-A', '最新 R = R1983-A')
    ins_old = 'R1982-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '单圈族 $(BL)$ 全程闭式（$\\Phi$ 只依赖 $e,f,g$ 是否在圈上：$2t^{\\ell-2}(1+t)^{2n-3-\\ell}$、$t^{\\ell-3}(1+t)^{2n-3-\\ell}(1+2t)$ 或 $0$；门 $286/286$，R1983-A）；')
    stats_old = '文档统计：2304 行 / 603840 B。'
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
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))
    print('rblock annotation', bl, bb)
    print('counts R1983-A', t.count('R1983-A'))


if __name__ == '__main__':
    main()
