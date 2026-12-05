import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2055.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2055-A（$3$-连通具名图 $K_{3,3}$ 上的 XB 符号权核验：$534$ 项零负且不可约）.**
(i) 计算（`COMPUTATIONALLY_VERIFIED`）：取 $H=K_{3,3}$（部 $\{0,1,2\}$ 与 $\{3,4,5\}$），三点 $(u,v,w)=(0,1,3)$（$uv=01\notin E$、$vw=13\notin E$），$g=(2,4)$（避开三点）。全部边权符号化后 $\mathrm{CROSS}_0$ 有 $534$ 个单项，**系数全非负**，且 `factor` 不拆分（不可约）。
(ii) 领域核对（勘误记录）：本条首版脚本误取 $g=(1,5)$（含 $v=1$，出 XB 定义域），按规则十七与十八重跑后改用 $g=(2,4)$；本条只用域内实例。
(iii) 现状：XB 的符号权证据现含圈族 $C_5$–$C_8$（R2054-A）与 $3$-连通具名图 $K_{3,3}$；数值门累计 $137$ 例。
(iv) 读法：$K_{3,3}$ 上 $\mathrm{CROSS}_0$ 不可约（与 D-335 同向），故 $3$-连通 XB 与混合 $\Phi$ 同属"和级"正性现象。
状态：(i) 符号权核验；(ii) 勘误；(iii)(iv) 账与读法；XB 与混合 $\Phi$ 仍为纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2054-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2054-A', '最新 R = R2055-A')
    ins_old = '圈族 XB 闭式（$C_5,C_7,C_8$ 为平方因子乘积；R2054-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$K_{3,3}$ 上 XB 符号权核验（$534$ 项零负；R2055-A）；')
    stats_old = '文档统计：3144 行 / 743854 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2055-A'))


if __name__ == '__main__':
    main()
