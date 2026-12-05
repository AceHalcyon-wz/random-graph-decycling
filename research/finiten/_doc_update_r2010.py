import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2010.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2010-A（$D_2$ 的关联域：小样本因式全正与块分解归纳策略）.**
对 $f$ 与 $s$ 或 $t$ 关联的随机小图（$n=4$–$6$）逐例对 $D_2$ 作整系数分解，所得因式全部系数为正，例如
$$2t(1+t)(1+2t)Z_{C_3};\quad 2t(1+t)^2(1+2t)^2;\quad (1+3t)Z_{C_3}(30t^4+41t^3+26t^2+8t+1);\quad (1+2t)^3;\quad 0.$$
因式中的 $Z_{C_2}=1+2t$、$Z_{C_3}=1+3t+3t^2$ 提示 $D_2$ 在关联域上有乘积结构（与 R1992-A 的域内门 $1708/1708$ 一致）。
策略（未完成的归纳骨架）：展开 $s$ 处的块树。设 $f$ 在块 $B_0$、$g$ 在块 $B_1$。若 $B_0\ne B_1$，森林测度跨块独立，$D_2$ 化为各块数据的乘积；若 $B_0=B_1$，归约到该 $2$-连通块上的同名 $D_2$（$f$ 与新终端的关联保持）。故关联域可归约到“$2$-连通块 + $f$ 接终端”。
状态：因式样本为探针（非门）；块分解归纳 `OPEN`。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2009-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2009-A', '最新 R = R2010-A')
    ins_old = '（$56/106$；R2009-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$D_2$ 关联域因式全正探针与块分解归纳策略（R2010-A）')
    stats_old = '文档统计：2643 行 / 661169 B。'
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
    print('counts R2010-A', t.count('R2010-A'))

if __name__ == '__main__':
    main()
