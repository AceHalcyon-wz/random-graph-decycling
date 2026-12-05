import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2036.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2036-A（三终点分拆恒等式：$\Delta_3$ 只剩一个负项 $-Z_5Z_1$；$Z_{uw}^2\succeq Z_5Z_1$ 判否 D-328）.**
设 $H$ 与三点 $u,v,w$（$uv,vw\notin E(H)$）。按 $\{u,v,w\}$ 在森林中的连通分拆把 $Z$ 分成五块：$Z_1$（三点互不连通）、$Z_{uv},Z_{uw},Z_{vw}$（恰一对连通）、$Z_5$（三点同分量），$Z=Z_1+Z_{uv}+Z_{uw}+Z_{vw}+Z_5$。于是 $R^{uv}=Z_{uv}+Z_5$、$R^{vw}=Z_{vw}+Z_5$、$R^{uw}=Z_{uw}+Z_5$、$D=Z_5$，代入 R2034-A(ii) 得
$$\Delta_3=Z_{uv}Z_{vw}+Z_{uw}\,(Z-Z_5)-Z_5Z_1 .$$
门：$K_4,C_4,W_4,C_5,K_{3,3}$ 与 $11$ 个随机图（$n=4$–$7$、$m=4$–$9$、按 $uv,vw\notin E(H)$ 取三元组）共 $16$ 例逐单项相等（$16/16$）。读法：$\Delta_3$ 只有一个负项 $-Z_5Z_1$（"三点全连通"乘"三点全分离"），正项为中间层 $Z_{uv}Z_{vw}$ 与 $Z_{uw}$ 乘"非全连通"总量 $Z-Z_5$——这是 MTP 侧迄今最窄的显号缺口。
判否（D-328）：充分条件 $Z_{uw}^{2}\succeq Z_5Z_1$ 为假（$16$ 例中 $15$ 例失败，最差 $K_{3,3}$ 上 $-16$），故不能只在"$u{\sim}w$ 层"上作 log-凹型论证；真实补偿必须动用 $Z_{uv}Z_{vw}$。
注入路线的一处精确障碍：把 $(F\in Z_5,\,G\in Z_1)$ 映到 $(F-e_v,\ G+e_v)$（$e_v$ 取 $F$ 上 $v$ 分支在中位点处的首边）保多重集且落在 $Z_{uw}\times Z_1$，但 $G+e_v$ 未必无圈；当三条分支首边的两端在 $G$ 中各自同分量（"中位簇"情形）时三支同时失效，故须先在 $G$ 侧换边，本弧未找到该换边。
状态：恒等式 `PROVED`（含门）；D-328 为判否；纸面口 = 上式右端 $\succeq0$；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2035-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2035-A', '最新 R = R2036-A')
    ins_old = '强条件 $A\\ge B$ 判否 D-327，R2035-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '三终点分拆恒等式 $\\Delta_3=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$（唯一负项 $-Z_5Z_1$；充分条件 $Z_{uw}^2\\succeq Z_5Z_1$ 判否 D-328；R2036-A）；')
    stats_old = '文档统计：2965 行 / 710019 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2036-A'))


if __name__ == '__main__':
    main()
