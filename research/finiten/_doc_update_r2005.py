import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2005.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2005-A（三阶权混合导数 $(SUP_3)$ 与全阶符号猜想 $(TP^{\partial})$.）**
对三个互异边 $h_1,h_2,h_3\notin\{e,f\}$，$\Delta_{ef}$ 在每个权中是二次的，故三阶混合导数在权 $0$ 处由 $\pm1$ 权重的八点和精确给出：
$$\partial_{h_1}\partial_{h_2}\partial_{h_3}\Delta_{ef}=\tfrac18\sum_{\sigma\in\{\pm1\}^3}\sigma_1\sigma_2\sigma_3\,\Delta(\sigma_1,\sigma_2,\sigma_3).$$
门：随机 $n=5,6$ 图、相邻 $e,f$、随机三元组共 $47$ 例，$47/47$ 系数级非负（引擎自检：单边 $Z(w)=1+w$、三角形去两边 $Z=1+t$）。
猜想 $(TP^{\partial})$：对任意 $k\ge0$ 与互异边 $h_1,\dots,h_k\notin\{e,f\}$，$\partial_{h_1}\cdots\partial_{h_k}\Delta_{ef}\vert_{w=0}\succeq0$ 逐系数；$(SUP)$（R2002-A）是 $k=2$，本条为 $k=3$。
读法：这等价于“$\Delta_{ef}$ 作为其余边权的多项式是混合单调（全正）的”。与 Lorentzian 多项式的混合导数符号律同型，但本对象是 $Z$ 的乘积之差而非单个半域多项式，是否落入 Brändén–Huh 框架未知。$(BL^+)$ 的 $2A-B$ 是其虚拟边 $k=2$ 实例（R2002-A 关系段），$A-B+C$ 对应虚拟边的二阶方向。
状态：$(TP^{\partial})$ `CONJECTURAL`（$k=2$ 累计 $214$、$k=3$ 门 $47$）；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2004-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2004-A', '最新 R = R2005-A')
    ins_old = '（累计 $214$ 例；R2004-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；三阶权混合导数 $(SUP_3)$ $47/47$ 与全阶猜想 $(TP^{\\partial})$（R2005-A）')
    stats_old = '文档统计：2598 行 / 651855 B。'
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
    print('counts R2005-A', t.count('R2005-A'))

if __name__ == '__main__':
    main()
