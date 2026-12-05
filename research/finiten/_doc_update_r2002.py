import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2002.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2002-A（$\Delta$ 的权二重导数非负：$(SUP)$；$\Phi$ 对第三边权重的单调性）.**
对 $h_1,h_2\notin\{e,f\}$，$\Delta_{ef}$ 在每个边权中是二次的（$Z=Z_{H-h}+w_hZ_{H/h}$）。其在 $(w_{h_1},w_{h_2})=(0,0)$ 处（其余边权为 $t$）的混合二阶导由 $\pm1$ 权重精确提取：
$$\partial_{h_1}\partial_{h_2}\Delta_{ef}=\tfrac14\bigl[\Delta(1,1)-\Delta(1,-1)-\Delta(-1,1)+\Delta(-1,-1)\bigr]$$
（森林多项式对所有实权重有定义，二次性使该差分只留 $w_{h_1}w_{h_2}$ 项）。$(SUP)$：该混合导数 $\succeq0$ 逐系数。
门：随机 $n=5,6$ 图、相邻 $e,f$、随机 $h_1,h_2$ 共 $180$ 例，$180/180$ 系数级非负；引擎自检（单边 $Z(w)=1+w$；三角形去两边 $Z=1+t$）。
等价读数：$\partial_h\Phi(H,g)=\partial_h\partial_g\Delta_{ef}$，故 $(SUP)$ 即“$\Phi(H,g)$ 关于任何第三边 $h\notin\{e,f,g\}$ 的权重（在 $0$ 处）单调不减”。这不蕴含加边的有限增量单调性（D-282 的反例针对 $w_h:0\to t$），故无矛盾。
关系：$(BL^+)$ 的 $2A-B$ 与 $A-B+C$ 是同一混合导数把 $h_2$ 换为虚拟 $st$ 边（$\lambda$-位移）的版本；$(SUP)$ 是“实边版”，为 $(BL^+)$ 提供结构性支撑但不等价（虚拟边在 $\lambda=0$ 处不是图的边）。
状态：$(SUP)$ `CONJECTURAL`（门 $180/180$）；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2001-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2001-A', '最新 R = R2002-A')
    ins_old = '（R2001-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$\\Delta$ 权二重导数非负 $(SUP)$（$180/180$；$\\Phi$ 对第三边权重在 0 处单调；R2002-A）')
    stats_old = '文档统计：2580 行 / 648784 B。'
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
    print('counts R2002-A', t.count('R2002-A'))

if __name__ == '__main__':
    main()
