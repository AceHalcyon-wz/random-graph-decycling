import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1994.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1994-A（割点处的跨块相邻对：$\Phi\equiv0$；割点归约完备化）.**
引理（PROVED）：设 $e=uv$、$f=vw$ 是割点 $v$ 的不同块 $B_1$、$B_2$ 内的边，则对一切第三边 $g$ 有 $\Delta_{ef}(H)\equiv0$ 与 $\Phi(H,g)\equiv0$。
证明：割点处森林测度按块分解 $Z_H=\prod_B Z_B$；$e$ 的收缩只在 $B_1$ 内、$f$ 的收缩只在 $B_2$ 内，故 $Z_{H/e}=Z_{B_1/e}Z_{B_2}\prod_{\rm rest}$、$Z_{H/f}=Z_{B_1}Z_{B_2/f}\prod_{\rm rest}$、$Z_{H/ef}=Z_{B_1/e}Z_{B_2/f}\prod_{\rm rest}$，代入 $\Delta_{ef}=Z_{H/e}Z_{H/f}-Z_HZ_{H/ef}$ 得 $0$。删去或收缩 $g$（$g\ne e,f$）不改变“$e,f$ 分居 $v$ 的不同块”，故 $\Delta_{ef}(H-g)=\Delta_{ef}(H/g)=0$，$\Phi$ 的三项全为零。门：随机双块图（块内随机、割点相接）$815/815$ 例 $\Phi$ 恒零。
推论（割点归约完备化）：设 $H$ 有割点。(i) $e,f$ 同块 $B$：$g\in B$ 时 $\Phi(H,g)=\Phi(B,g)\prod_{B'\ne B}Z_{B'}^2$（R1878-A），$g\notin B$ 时 $\Phi(H,g)=2Z(H_2)Z_{H_2/g}\Delta_{ef}(B)$（R1984-A）；(ii) $e,f$ 异块：$\Phi\equiv0$（本条）。故 $(BL)$ 对一切图 $\Longleftarrow$ $(BL)$ 对一切 $2$-连通图——跨块情形所需的 $\Delta_{ef}(B)\succeq0$ 是 $(BL)$ 在 $B$ 上的推论（沿生成树逐边加入）。割点不构成额外障碍。
状态：引理与推论 `PROVED`；硬核收窄到 $2$-连通核（路径侧 $2$-和已由 R1993-A 解决）。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1993-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1993-A', '最新 R = R1994-A')
    ins_old = '（$1216/1216$、$1114/1114$；R1993-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '割点跨块相邻对 $\\Phi\\equiv0$ 与割点归约完备化（$(BL)$ 全图 $\\Longleftarrow$ $(BL)$ 全 $2$-连通；$815/815$ 恒零；R1994-A）；')
    stats_old = '文档统计：2493 行 / 631659 B。'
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
    print('counts R1994-A', t.count('R1994-A'))

if __name__ == '__main__':
    main()
