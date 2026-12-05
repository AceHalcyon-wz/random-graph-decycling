import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1999.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1999-A（$(ef;g)$ 分裂的 $\lambda$-系数非负：$(BL^+)$ 2-和传递性的全部图案就位）.**
设 $G=G_1\cup_{s,t}G_2$，$e,f\in G_1$、$g\in G_2$。在 $G_1$ 侧加符号 $st$ 边（$Z_{1,S}(\lambda)=z_S+\lambda w_S$、$R^{st}_{1,S}(\lambda)=r_S+\lambda w_S$），R1992-A 的三项 $B$ 形逐项成为 $\lambda$-二次：
$$\Phi_{G+\lambda st}=\sum_{i=0}^{2}\lambda^i\bigl[2Z_{2,\emptyset}Z_{2,g}\alpha_i+2R_{2,\emptyset}R_{2,g}\beta_i+(Z_{2,\emptyset}R_{2,g}+R_{2,\emptyset}Z_{2,g})\gamma_i\bigr],$$
其中 $\alpha(\lambda)=Z_{1,e}(\lambda)Z_{1,f}(\lambda)-Z_{1,\emptyset}(\lambda)Z_{1,ef}(\lambda)$、$\beta$ 同形以 $R$ 替换、$\gamma(\lambda)=Z_{1,\emptyset}R_{1,ef}+R_{1,\emptyset}Z_{1,ef}-Z_{1,e}R_{1,f}-R_{1,e}Z_{1,f}$（各在 $\lambda$）。
门：随机 $G_1,G_2$ 上 $117$ 例，三组 $\lambda$-系数（$i=0,1,2$）各 $117/117$ 系数级非负；$i=0$ 即 R1992-A 的三项 $B$ 形本身。
合并：与 R1996-A（三标记边全在同侧：$\Phi_{G+\lambda st}=w^2A_1+rwA_1'+\tfrac{r^2}{2}A_1''$）与 R1998-A（$(e;fg)$：$\Phi_{G+\lambda st}\equiv D_1D_2$）一起，$(BL^+)$ 的 2-和传递性在三种分布图案下全部成立（分裂情形条件于 $D_1,D_2$）。故 $(BL)$ 对一切 $2$-连通图 $\Longleftarrow$ $(BL^+)$ 于 $3$-连通图 $+$ $D_1\succeq0$ $+$ $D_2\succeq0$（关联域）。
状态：$\lambda$-系数门 `CONJECTURAL`（未写成证明）；其余链条 `PROVED`。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1998-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1998-A', '最新 R = R1999-A')
    ins_old = '（$36/36$；R1998-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$(ef;g)$ 分裂 $\\lambda$-系数非负（三组各 $117/117$；R1999-A）——$(BL^+)$ 2-和传递性三种分布图案全部就位；')
    stats_old = '文档统计：2552 行 / 643357 B。'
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
    print('counts R1999-A', t.count('R1999-A'))

if __name__ == '__main__':
    main()
