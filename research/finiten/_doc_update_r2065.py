import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2065.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2065-A（$e$ 与三点不同块时单调性（即 XB）已证：块外 ${2tZ_1Z_2T(H_1)}$ 形）.**
(i) 定理（`PROVED`，含 $3$ 例门）：设 $H=H_1\oplus_c H_2$（$H_1\cap H_2=\{c\}$）、三点在 $H_1$、$e\in E(H_2)$。由块乘性（R2035-A）$T(H)=Z(H_2)^{2}T(H_1)$、$T(H-e)=Z(H_2-e)^{2}T(H_1)$、$T(H/e)=Z(H_2/e)^{2}T(H_1)$ 与 $Z(H_2)=Z(H_2-e)+t_eZ(H_2/e)$，得
$$T(H)-T(H-e)-t_e^{2}T(H/e)=2t_e\,Z(H_2-e)\,Z(H_2/e)\,T(H_1)\ \succeq\ 0\quad(\text{若 }T(H_1)\succeq0).$$
门：三角与三角、三角与路、$C_4$ 与三角三例逐项相等。
(ii) 推论：单调性引理（$=$ XB $=$ 超可加）只剩"**$e$ 与三点同块**"的情形；块外情形由本条与 R2052-A（$\mathrm{CROSS}_0$ 侧）双证闭合，且两式相容（对应 $\partial_{t_e}T=2t_eZ(H_2/e)^{2}T(H_1)+2Z(H_2-e)Z(H_2/e)T(H_1)=2Z(H_2/e)Z(H_2)T(H_1)$）。
(iii) 归约终态：$\mathrm{MTP}\Longleftarrow$ 四类 $uw$-侧（已证）$+$ 同块单调性；"同块"即 $2$-连通核——与最初 $\mathrm{MTP}(3\text{-连通})$ 形态一致，但内容已压缩为"一条边的单调性"。
状态：(i) 定理（含门）；(ii)(iii) 推论与归约终态；同块单调性仍 `OPEN`；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2064-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2062-A', '最新 R = R2062-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    pass  # skip clause insert
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3227 行 / 757476 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2065-A'))


if __name__ == '__main__':
    main()
