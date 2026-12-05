import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2007.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2007-A（$(BL^+)$ 扩展具名 $3$-连通表：$K_{4,4}$、$W_6$、五棱柱、Heawood；$g=uw$ 陷阱复现）.**
子集引擎逐位核验：$K_{4,4}$（$n=8,m=16$）$8/8$；$W_6$（$n=7,m=12$）在 $(BL)$ 定义域内 $12/12$；五棱柱（$n=10,m=15$）$6/6$；Heawood（$n=14,m=21$）$3/3$——$A$、$2A-B$、$A-B+C$ 三系数全非负。
陷阱复现：未过滤 $g=uw$ 的脚本在 $W_6$ 上给出一例“负系数”（$g$ 恰为闭合边 $uw=(6,0)$，$A=[0,-1,-21,\dots]$）；按 $(BL)$ 定义域剔除该退化样本后 $12/12$ 全正。这与 R1977-A/R1978-A 的 $D_1/D_2$ 退化勘误同源，再次说明 $(BL)$ 只能在 $g\ne uw$ 上检验（引擎纪律）。
状态：具名表为门；一般 $3$-连通 $(BL^+)$ 仍开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2006-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2006-A', '最新 R = R2007-A')
    ins_old = '（累计 $382$ 例；R2006-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；具名 $3$-连通表扩展 $K_{4,4}$/$W_6$/五棱柱/Heawood 全零违例与 $g=uw$ 陷阱复现（R2007-A）')
    stats_old = '文档统计：2619 行 / 656641 B。'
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
    print('counts R2007-A', t.count('R2007-A'))

if __name__ == '__main__':
    main()
