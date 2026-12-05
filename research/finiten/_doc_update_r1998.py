import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1998.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1998-A（$(e;fg)$ 分裂的 $\lambda$-稳定性：$\Phi_{G+\lambda st}\equiv D_1D_2$）.**
设 $G=G_1\cup_{s,t}G_2$，$e\in G_1$、$f,g\in G_2$。在 $G_1$ 侧加符号 $st$ 边后，逐 $S$ 有
$$Z_{1,S}(\lambda)=z_S+\lambda w_S,\qquad R^{st}_{1,S}(\lambda)=r_S+\lambda w_S\quad(w_S=z_S-r_S),$$
（含新边的森林恰为不连通 $s,t$ 的森林）。代入 R1992-A 的第一因子
$$D_1(\lambda)=Z_{1,\emptyset}(\lambda)R_{1,e}(\lambda)-Z_{1,e}(\lambda)R_{1,\emptyset}(\lambda),$$
其 $\lambda^1$ 系数为 $(z_\emptyset w_e-z_ew_\emptyset)+(w_\emptyset r_e-r_\emptyset w_e)=-D_1+D_1=0$，$\lambda^2$ 系数为 $w_\emptyset w_e-w_ew_\emptyset=0$，故 $D_1(\lambda)\equiv D_1$ 与 $\lambda$ 无关；第二因子 $D_2$ 只依赖 $G_2$，亦不变。于是
$$\Phi_{G+\lambda st}\equiv D_1\,D_2\quad(\text{常数于 }\lambda).$$
门：$\lambda=t$ 时 $\Phi_{G+st}=D_1D_2$ 在随机（无 $st$ 边）$G_1,G_2$ 上 $36/36$ 逐位精确。
推论：$(e;fg)$ 分裂下 $(BL^+)$ 于 $G$ $\Longleftrightarrow$ $D_1\succeq0$ 且 $D_2\succeq0$（无额外 $\lambda$-条件）；该分裂的 $(BL^+)$ 完全归结为 R1725-D 与 $D_2$ 的关联域。与 R1996-A（全在同侧）、R1992-A（分裂两式）合并：$2$-和传递性除 $(ef;g)$ 分裂外全部就位。
状态：$\lambda$-稳定性 `PROVED`；$D_1,D_2$ 仍为门（$D_2$ 域已定位）；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1997-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1997-A', '最新 R = R1998-A')
    ins_old = '例；R1997-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$(e;fg)$ 分裂的 $\\lambda$-稳定性 $\\Phi_{G+\\lambda st}\\equiv D_1D_2$（$36/36$；R1998-A）；')
    stats_old = '文档统计：2541 行 / 641872 B。'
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
    print('counts R1998-A', t.count('R1998-A'))

if __name__ == '__main__':
    main()
