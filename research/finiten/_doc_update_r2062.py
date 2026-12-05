import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2062.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2062-A（唯一引理的随机档门：$\partial T/\partial t_e\succeq0$ 在 $15$ 个随机实例上零违例）.**
(i) 门（`COMPUTATIONALLY_VERIFIED`）：随机图（$n=4$–$6$、$m=4$–$9$、随机相邻三元组满足 $uv,vw\notin E$）中 $15$ 个非平凡实例（$T\not\equiv0$）上，对**每条边**的 $\partial T/\partial t_e$ 系数全非负，违例 $0$。合并具名图门（$C_5,C_6,K_4,K_{3,3}$、蝴蝶图，R2061-A），单调性引理的机检共 $20$ 个实例。
(ii) 现状账：唯一纸面口即单调性引理；其等价形式（XB、超可加）另有 $137$ 例数值门、$1$-和 $4$ 例、$C_5$–$C_8$ 闭式、$K_{3,3}$ 符号权、臂型边 $3$ 例。
(iii) 结论：$\mathrm{MTP}$ 的全部未证内容现为一条"逐边系数级单调性"，口径（全边、任意三点、系数级）已完全钉死，可直接作为后续攻关对象。
状态：(i) 门；(ii)(iii) 账与结论；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2061-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2062-A', '最新 R = R2062-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3209 行 / 754677 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2062-A'))


if __name__ == '__main__':
    main()
