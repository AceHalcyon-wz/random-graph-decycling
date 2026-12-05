import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2054.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2054-A（圈族上的 XB 闭式：$\mathrm{CROSS}_0$ 呈"平方因子乘积"或"线性乘非负多项式"）.**
(i) 闭式（`PROVED`（逐 $n$）+精确计算）：取 $H=C_n$、$g$ 避开三点：
$C_5$ 三点 $(0,1,2)$、$g=3$ 时 $\mathrm{CROSS}_0=c_2c_4(1+c_2)(1+c_4)$（$4$ 项）；
$C_7$ 三点 $(0,2,4)$、$g=6$ 时 $\mathrm{CROSS}_0=c_0^{2}c_1^{2}c_4c_5(1+c_4)(1+c_5)(1+c_2+c_3)^{2}$（$24$ 项）；
$C_8$ 三点 $(0,2,4)$、$g=6$ 时 $\mathrm{CROSS}_0=c_4c_5c_7(1+c_4)(1+c_5)(1+c_7)(1+c_0+c_1)^{2}(1+c_2+c_3)^{2}$（$288$ 项）；
$C_6$ 三点 $(0,2,4)$、$g=1$ 时 $\mathrm{CROSS}_0=(1+c_0)\,P$，$P$ 有 $136$ 项、系数全非负。
(ii) 结论：圈族上 XB 成立；除 $C_6$ 外均呈"乘积 + 平方因子"形态，与 R2044-A 的平方因子定理同型。
(iii) 注：$C_6$ 的例外（线性因子乘一个 $136$ 项因子）说明平方因子并不普遍——与 D-335（混合 $\Phi$ 不可约）同向，也再次说明基类/同块的正性本质上是"和级"的。
状态：(i)(ii) 逐 $n$ 闭式与结论；(iii) 读法；XB 的剩余纸面口缩为"一般 $2$-连通同块"；混合 $\Phi\succeq0$ 仍开；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2053-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2053-A', '最新 R = R2054-A')
    ins_old = '$\\min\\mathrm{CROSS}_0=0$（R2053-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '圈族 XB 闭式（$C_5,C_7,C_8$ 为平方因子乘积；R2054-A）；')
    stats_old = '文档统计：3134 行 / 742582 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2054-A'))


if __name__ == '__main__':
    main()
