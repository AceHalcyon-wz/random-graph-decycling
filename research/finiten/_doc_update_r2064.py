import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2064.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2064-A（圈族上的单调性：$C_5$–$C_8$ 全部边的 $\partial T/\partial t_e$ 系数非负）.**
(i) 计算（`COMPUTATIONALLY_VERIFIED`）：对 $H=C_n$（$n=5,6,7,8$）与三点（$C_5$ 取 $(0,1,2)$，其余取 $(0,2,4)$），全部 $n$ 条边的 $\partial T/\partial t_e$ 逐系数非负，无例外。故单调性引理在圈族上成立（含无穷族的有限片段）。
(ii) 累计：单调性引理已在圈族 $C_5$–$C_8$、具名图 $K_4,K_5,W_5,K_{3,3}$、蝴蝶图、$15$ 个随机实例上核对，共 $22+$ 例。
(iii) 现状不变：唯一纸面口 $=$ 单调性引理；其等价形式（XB、超可加）与 $(SUP)$ 同族。
状态：(i)(ii) 门与累计；(iii) 账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2063-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2062-A', '最新 R = R2062-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3221 行 / 756612 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2064-A'))


if __name__ == '__main__':
    main()
