import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2038.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2038-A（分拆形的四项加强全部判否（D-329、D-330）；单边迁移的精确失效条件）.**
在 R2036-A 的分拆形 $T:=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$ 上逐项检验四个"更易证"的替代目标。
(i) D-329：$Z_{uw}^{2}\succeq Z_5Z_1$ 与 $Z_{uv}Z_{vw}\succeq Z_5Z_1$ 都为假（$30$ 例中分别只 $14$、$14$ 例成立，最差 $-16$、$-14$）。故"某个中层乘积支配上下层乘积"的 log-凹型加强均不成立。
(ii) D-330：由 $Z-Z_5=Z_1+Z_{uv}+Z_{uw}+Z_{vw}$ 得两个充分条件 $S_1=Z_{uv}Z_{vw}+Z_{uw}^{2}-Z_5Z_1$ 与 $S_2=(Z_{uv}+Z_{uw})(Z_{vw}+Z_{uw})-Z_5Z_1$；实测 $S_1$ 仅 $20/32$（最差 $-12$）、$S_2$ 仅 $26/32$（最差 $-4$），故二者亦不成立。合起来：$T\succeq0$ 是真正的两项相消，任何"只留一个乘积项"或"把三项并成两个因子"的路线都不能证明它。
(iii) 单边迁移的构造与失效条件（`PROVED`）：设 $F\in Z_5$，它在 $\{u,v,w\}$ 上的分量是树 $T$、中位点 $m$、三臂 $A_u,A_v,A_w$（$T=A_u\uplus A_v\uplus A_w$，两两只在 $m$ 相交）。对 $A_v$ 的任一边 $e$，有 $F-e\in Z_{uw}$（$u,w$ 经 $m$ 仍连通，$v$ 落在 $A_v$ 的 $v$-侧）；若 $e$ 的两端分居 $G$ 的两个分量（$G\in Z_1$），则 $G+e$ 是森林且 $G+e\notin Z_5$，于是 $(F-e,\,G+e)\in Z_{uw}\times(Z-Z_5)$，且多重集守恒。失效条件精确为"整条 $A_v$ 落在 $G$ 的单个分量内"（此时 $A_v$ 的每条边的两端都在同一 $G$-分量内）。
(iv) 该路线剩下的唯一缺口是**单射性**：同一像 $(F',G')$ 可由不同的 $(F,G)$ 与不同的 $e$ 产生（$F=F'+e$、$G=G'-e$ 对多个候选 $e$ 都合法），尚无规范选 $e$ 的规则，故记为 `OPEN`，不作证明使用。
(v) 读数：$T$ 在 $32$ 例（$n=4$–$7$、$m=3$–$8$、$uv,vw\notin E(H)$）上全零负，与 (i)(ii) 的反例数据同批取得。
状态：(i)(ii) 判否（含反例数据）；(iii) 构造 `PROVED`（含论证）；(iv) 单射性 `OPEN`；(v) 门 `COMPUTATIONALLY_VERIFIED`；MTP 仍 `CONJECTURAL`，纸面口不变；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2037-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2037-A', '最新 R = R2038-A')
    ins_old = '三顶点形在 $3$-连通图上门 $30/30$（R2037-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '分拆形四项加强全部判否（D-329、D-330）与单边迁移构造（单射性 OPEN；R2038-A）；')
    stats_old = '文档统计：2979 行 / 713067 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2038-A'))


if __name__ == '__main__':
    main()
