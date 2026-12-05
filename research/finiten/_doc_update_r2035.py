import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2035.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2035-A（三顶点连接形的三条新读数：三角形闭式、块因子化、逐单项瓶颈与 $A\ge B$ 判否 D-327）.**
(i) 三角形闭式（`PROVED`+门）：取 $H=C_3$、三点即其三个顶点（此时 $uv,vw,uw$ 都是 $H$ 的边），则
$$\Delta_3(H)=x_{uw}\,(1+x_{uw}),$$
即巨大相消后只剩 $uw$ 边权的两项；逐单项核对（引擎给 $((0,0,1),1),((0,0,2),1)$，在权重 $1$ 处取值 $2$，与 $R^{uv}=R^{vw}=R^{uw}=4$、$Z=7$、$D=3$ 的手算 $16+28-42=2$ 一致）。故"$uv,vw\in E(H)$ 的退化三元组"并不必然给负值（R2034-A(iv) 的相邻性判据说的是 $\Delta_{ef}$ 的系数级，不是本表达式的系数级）。
(ii) 块因子化（`PROVED`+门）：若三点同处 $H$ 的一个块 $B$、其余块的森林多项式之积为 $Z_{\rm rest}$，则
$$\Delta_3(H)=Z_{\rm rest}^{2}\,\Delta_3(B),$$
因为三点间的连接和都整体乘以 $Z_{\rm rest}$（连接路径不能进出其它块）。门：$H=C_5\cup C_3$（共享一割点）、三点为 $C_5$ 上 $2,0,3$，两侧各 $1656$ 个单项逐项相等，且 $\Delta_3(H)$ 零负。故三顶点形与 MTP 同构地只需处理 $2$-连通 $H$。
(iii) 逐单项瓶颈（`COMPUTATIONALLY_VERIFIED`）：把 $\Delta_3$ 按 $x^{m}$ 展开，系数 $=A(m)+C_c(m)-2B(m)$，其中 $A(m)$ 为有序森林分裂 $(F_1,F_2)$（$F_1\uplus F_2=m$、$F_1\models u{\sim}v$、$F_2\models v{\sim}w$）之数，$C_c(m)$ 为 $F_2\models u{\sim}w$ 之数，$B(m)$ 为 $F_2\models u{\sim}v{\sim}w$ 之数。实测（$K_4,K_{3,3},C_4,W_4$ 与随机图，全部三元组）系数恒 $\ge0$ 且**多处取等**（$K_{3,3}$ 上最小值恰 $0$），故不等式在单项级紧。
(iv) 判否（D-327）：强条件"$A(m)\ge B(m)$ 对每个 $m$"为假——$K_{3,3}$ 上最差 $A-B=-28$，$3946/10457$ 个单项有 $A<B$；由于 $C_c(m)\ge B(m)$ 逐项成立，任何证明都必须显式用 $C_c-B$ 的补偿分裂，不能用"强条件 + 平凡松弛"。
(v) 相容读数：$94+95$ 个"$uv,vw\notin E(H)$"三元组（$n=3$–$7$，$m\le9$）与若干退化三元组（$C_3$、$K_4$ 的含边三元组）上 $\Delta_3$ 全零负，与 MTP 门（$7923$ 对）相容。
状态：(i)(ii) `PROVED`（各含门）；(iii)(iv) 门与判否；(v) 读数；MTP 仍 `CONJECTURAL`，纸面口 = $2$-连通 $H$ 上的三顶点不等式；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2034-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2034-A', '最新 R = R2035-A')
    ins_old = 'D-326 乘积加强判否；R2034-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '三顶点形另有三角闭式 $\\Delta_3(C_3)=x_{uw}(1+x_{uw})$、块因子化 $\\Delta_3(H)=Z_{\\rm rest}^2\\Delta_3(B)$ 与逐单项瓶颈 $A+C_c-2B\\ge0$（强条件 $A\\ge B$ 判否 D-327，R2035-A）；')
    stats_old = '文档统计：2953 行 / 707461 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2035-A'))


if __name__ == '__main__':
    main()
