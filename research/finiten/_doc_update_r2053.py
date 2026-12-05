import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2053.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2053-A（XB 稀疏档门与紧致性：$\min\mathrm{CROSS}_0=0$）.**
(i) 门扩（`COMPUTATIONALLY_VERIFIED`）：$39$ 个更稀疏实例（$n=6$–$8$、$m=8$–$11$、$uv,vw\notin E(H)$、$g$ 避开三点）上 $\mathrm{CROSS}_0$ 零负，最差系数恰为 $0$——即 XB 在这些实例上**取等**（同批 $T$ 亦零负、最差 $0$）。累计 XB 读数 $98+39=137$ 例。
(ii) 读法：XB 与 $T\succeq0$ 都在构形上取等（森林上恒等为零，R2043-A(ii)；稀疏档出现 $0$-系数），故两者都是"无余量"型命题；任何证明必须在这两类取等构形上退化为恒等式——再次排除带余量的估计型证明，指向对合/平方和。
(iii) 归约账不变：$T\succeq0$ 的剩余 = 混合 $uvw$ 的 $\Phi\succeq0$ 与（同块/2-连通）XB；基类四类与 $1$-和归约保持。
状态：(i)(ii) 门与读法；(iii) 账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2052-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2052-A', '最新 R = R2053-A')
    ins_old = '$\\mathrm{CROSS}_0=2Z(H_2-g)Z(H_2/g)T(H_1)$（R2052-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + 'XB 稀疏档门 $39$ 例（累计 $137$）与紧致性 $\\min\\mathrm{CROSS}_0=0$（R2053-A）；')
    stats_old = '文档统计：3128 行 / 741551 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2053-A'))


if __name__ == '__main__':
    main()
