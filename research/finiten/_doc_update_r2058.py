import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2058.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2058-A（$\partial\Phi/\partial t_v\succeq0$ 的核对与"极化恒等式"读法：单调性引理即第三种极化形）.**
(i) 核对（`COMPUTATIONALLY_VERIFIED`）：对 $uvw{+}uw$、$2uvw$（两臂分别）计算 $\partial\Phi/\partial t_v$，项数 $19,20,20$，系数全非负。故 R2057-A(i) 的单调性由"逐系数导数非负"蕴含，后者形态更锐、更适合纸面。
(ii) 极化恒等式（`PROVED`）：$Z_\pi$ 对单条边权 $t$ 是线性的（$Z=Z_{H-e}+t\,Z_{H/e}$），故 $\partial_t Z_\pi=Z_\pi(H/e)$；于是
$$\frac{\partial T}{\partial t_v}=Z_{vw}\,\partial Z_{uv}+Z_{uv}\,\partial Z_{vw}+\partial Z_{uw}\,(Z-Z_5)+Z_{uw}\,\partial(Z-Z_5)-\partial Z_5\,Z_1-Z_5\,\partial Z_1,$$
其中所有 $\partial Z_\pi$ 都是把该 $v$-臂边收缩后的同型五点计数。而分母 $\prod(1+p+q)^2$ 不含 $v$-臂权，故 $\partial_{t_v}\Phi=[\partial_{t_v}T]/\prod(1+p+q)^2$。
(iii) 读法：$\partial_{t_v}T$ 与 $\mathrm{CROSS}_0$（R2040-A）、$\partial_x\Delta\vert_{x=1}$（R1978-A）同属"二次型的极化项"，故单调性引理与 XB、$(SUP)$ 是同一族"极化正性"；后者已有 $180/180$ 门（R2002-A）与纸面骨架，可望移植。
状态：(i) 门；(ii) 恒等式；(iii) 读法；混合 $\Phi\succeq0$ 现只剩 $\partial_{t_v}\Phi\succeq0$ 一条；XB 同块仍开；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2057-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2057-A', '最新 R = R2058-A')
    ins_old = '（混合情形缩为一条单调性引理；R2057-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '单调性的导数形式 $\\partial_{t_v}\\Phi\\succeq0$ 与其极化恒等式读法（R2058-A）；')
    stats_old = '文档统计：3170 行 / 748094 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2058-A'))


if __name__ == '__main__':
    main()
