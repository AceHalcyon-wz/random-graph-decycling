import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2004.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2004-A（$(SUP)$ 的具名稠密图门）.**
对 $K_5$、$K_6$、$K_{3,3}$、Petersen、$W_5$（相邻对 $e,f$；$h_1,h_2$ 随机取自其余边），按 R2002-A 的 $\pm1$ 权重四点差分精确提取 $\partial_{h_1}\partial_{h_2}\Delta_{ef}$ 并查系数级非负：$8+6+8+4+8=34$ 例，$34/34$ 零违例。合并 R2002-A 的随机 $n=5,6$ 的 $180/180$，$(SUP)$ 累计 $214$ 例。
状态：$(SUP)$ `CONJECTURAL`（门 $214$ 例）；一般证明仍开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2003-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2003-A', '最新 R = R2004-A')
    ins_old = '（R2003-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$(SUP)$ 具名稠密图门 $34/34$（累计 $214$ 例；R2004-A）')
    stats_old = '文档统计：2594 行 / 651289 B。'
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
    print('counts R2004-A', t.count('R2004-A'))

if __name__ == '__main__':
    main()
