import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2006.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2006-A（$(TP^{\partial})$ 在随机 $3$-连通 $n=7$–$9$ 上的稳健性门）.**
随机 $3$-连通图（$n=7$–$9$、$m=n+2$ 至 $n+5$，顶点连通度 $\ge3$ 显式核验）共 $12$ 张，相邻对 $e,f$ 随机、$h$ 随机：$k=2$ 混合导数 $48/48$、$k=3$ 混合导数 $48/48$，均系数级非负（同一 $\pm1$ 权重提取法）。合并已有门，$(TP^{\partial})$ 累计：$k=2$ 共 $262$（$180+34+48$）、$k=3$ 共 $95$（$47+48$）、$k=4$ 共 $25$，零违例；森林上一切 $k$ 已 `PROVED`（R2005-A）。
状态：$(TP^{\partial})$ `CONJECTURAL`（门累计 $382$ 例）；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2005-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2005-A', '最新 R = R2006-A')
    ins_old = '（R2005-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$(TP^{\\partial})$ 随机 $3$-连通 $n=7$–$9$ 稳健性 $k=2,3$ 各 $48/48$（累计 $382$ 例；R2006-A）')
    stats_old = '文档统计：2615 行 / 655753 B。'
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
    print('counts R2006-A', t.count('R2006-A'))

if __name__ == '__main__':
    main()
