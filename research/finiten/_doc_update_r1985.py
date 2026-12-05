import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1985.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1985-A（圈上 $\Delta$ 的精确幂与仙人掌族 $(BL)$ 的完整证明）.**

圈上配对闭式（PROVED）：$C_\ell$（$\ell\ge4$）相邻 $e,f$ 满足 $Z=(1+t)^\ell-t^\ell$、$Z_e=(1+t)^{\ell-1}-t^{\ell-1}$、$Z_{ef}=(1+t)^{\ell-2}-t^{\ell-2}$，故
$$\Delta_{ef}(C_\ell)=\big((1+t)^{\ell-1}-t^{\ell-1}\big)^2-\big((1+t)^\ell-t^\ell\big)\big((1+t)^{\ell-2}-t^{\ell-2}\big)=\big[t(1+t)\big]^{\ell-2};$$
$\ell=3$ 时 $Z_{ef}=1$ 同式成立（$\Delta=t(1+t)$）。门：$\ell=3$–$8$ 精确。特别地圈上 Kahn 是精确幂而非仅非负。

仙人掌族 $(BL)$（PROVED）：设 $H$ 为仙人掌（每边至多在一个圈内），$e,f$ 相邻、$g\ne uw$。按 $g$ 所在块分两类：
（i）$g$ 与 $e,f$ 同块：R1878-A 给 $\Phi(H,g)=\Phi(\text{块},g)Z(\text{余})^2$；块为边时 $e,f$ 不在该块（不成立），块为圈时由 R1983-A 的闭式 $\Phi\succeq0$。
（ii）$g$ 与 $e,f$ 异块：R1984-A 给 $\Phi(H,g)=2Z(H_2)Z_{H_2/g}\Delta_{ef}(\text{对所在块})$；对所在块必为圈（$e,f$ 相邻需至少两条边），由本条的 $\Delta=[t(1+t)]^{\ell-2}\succeq0$。
故 $(BL)$ 对整个仙人掌族成立，从而 Kahn $k=2$ 在该族成立（比 R1771-A 的 $\Delta$ 块乘性更强的一档：这里给出的是边超加性）。门：随机仙人掌 $250/250$ 零违例（含 $g$ 与对同块/异块两型）、$D(3,3)/D(3,4)/D(4,4)$ 哑铃三型闭式相符。

状态：圈 $\Delta$ 幂式与仙人掌 $(BL)$ `PROVED`。局限：仙人掌以外的 $2$-连通块（$\theta$ 图起）仍开；$\theta$ 族数值显示 $\Phi$ 依赖 $g$ 在路径上的位置（非仅“是否在圈上”），需更细分类。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1984-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1984-A', '最新 R = R1985-A')
    ins_old = 'R1984-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '圈上 $\\Delta=[t(1+t)]^{\\ell-2}$ 与仙人掌族 $(BL)$ 完整证明（R1985-A）；')
    stats_old = '文档统计：2339 行 / 608653 B。'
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
    print('counts R1985-A', t.count('R1985-A'))


if __name__ == '__main__':
    main()
