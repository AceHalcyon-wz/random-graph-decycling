import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1984.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1984-A（割点两侧的 $\Phi$ 分解：跨块情形 $\Phi(H,g)=2Z(H_2)Z_{H_2/g}\Delta_{ef}(H_1)$；(BL) 的割点归约补全，哑铃族闭环）.**

设 $v$ 为 $H$ 的割点，$H-v$ 的分量分为两类：含 $e,f$ 者与 $v$ 合成 $H_1$，其余与 $v$ 合成 $H_2$；设 $g\in E(H_2)$。则对每个 $S\subseteq\{e,f,g\}$ 森林多项式按割点分解 $Z_{H/S}=Z_{H_1/S\cap\{e,f\}}\cdot Z_{H_2/S\cap\{g\}}$，代入 R1981-A 的纯-$H$ 括号，四项两两相同，得
$$\Phi(H,g)=2\,Z(H_2)\,Z_{H_2/g}\,\Delta_{ef}(H_1).$$
证明为两行因式分解（无需附加假设）；门：随机割点图（$e,f$ 在同侧块、$g$ 在另一侧块）$288/288$ 逐位精确。

推论：因 $2Z(H_2)Z_{H_2/g}>0$（常数项为正），**跨块情形 $(BL)\iff\Delta_{ef}(H_1)\succeq0$（即块内 Kahn）**。与 R1878-A 的同块情形 $\Phi(H,g)=\Phi(H_1,g)Z(H_2)^2$ 合并，$(BL)$ 的割点归约在两侧情形都成立：同块时归约到 $g$ 所在块，异块时归约到对所在块的 $\Delta$。

哑铃族：两块均为圈，同块由 R1983-A 闭式给出、异块由圈上 Kahn（R1886-A 闭式）给出，故 **$(BL)$ 对一切哑铃图成立**（两圈共点、任意圈长与 $e,f,g$ 位置）。门：$D(3,3)$、$D(3,4)$、$D(4,4)$ 的三种位置型与闭式逐位相符（如 $e,f$ 在 $C_1$、$g$ 在 $C_2$ 时 $\Phi=2Z(C_2)Z_{C_2/g}\Delta(C_1)$）。

状态：分解恒等式与哑铃族 `PROVED`；一般 $2$-连通块仍开（$g$ 与 $e,f$ 同块时即原 $(BL)$）。局限：不覆盖 $g$ 与 $e,f$ 同块且块为一般 $2$-连通的情形。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1983-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1983-A', '最新 R = R1984-A')
    ins_old = 'R1983-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '割点跨块分解 $\\Phi(H,g)=2Z(H_2)Z_{H_2/g}\\Delta_{ef}(H_1)$（$288/288$）与哑铃族 $(BL)$ 闭环（R1984-A）；')
    stats_old = '文档统计：2327 行 / 606922 B。'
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
    print('counts R1984-A', t.count('R1984-A'))


if __name__ == '__main__':
    main()
