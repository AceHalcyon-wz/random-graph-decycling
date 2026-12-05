import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2061.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2061-A（唯一纸面口的最终形态：$T$ 对每条边权系数级单调不减；与 XB、超可加等价）.**
(i) 等价链（`PROVED`）：由 R2059-A 有 $\partial_{t_e}T=2t_eT(H/e)+\mathrm{CROSS}_0(H,e)$，取 $t_e=0$ 得 $\mathrm{CROSS}_0(H,e)=\partial_{t_e}T\vert_{t_e=0}$。于是（配合 $T(H/e)\succeq0$，即主靶在收缩图上）
$$\mathrm{XB}\iff\frac{\partial T}{\partial t_e}\succeq0\ \ (\forall e)\iff T(H)\succeq T(H-e)+t_e^{2}T(H/e)\iff T\ \text{对每条边权系数级单调不减}.$$
(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$\partial T/\partial t_i$ 在 $C_5$（$T$ 有 $8$ 项）、$C_6$（$144$）、$K_4$（$27$）、$K_{3,3}$（$1471$）、蝴蝶图（$46$）上对**每条边**系数全非负，违例总数 $0$。
(iii) 读法：唯一纸面口 $=$"$\Delta$ 的三顶点形对每条边权单调"，与文档 R1971-A（$H_1$ 加边单调，门 $367/0$）、R1974-A（逐壳加边单调 `SM`）同族；其论证骨架（逐壳分解加电学/转移电流）可望移植。
(iv) 归纳结构（两行）：森林上 $T\equiv0$（R2039-A 基态）；若"逐边单调"成立且 $T(H/e)\succeq0$，则把各边权从 $0$ 连续增大即得 $T(H)\succeq0$——**整条 $\mathrm{MTP}$ 链只差这一条单调性引理**。
状态：(i) 等价链；(ii) 门；(iii)(iv) 读法与归纳骨架；单调性引理仍 `OPEN`（唯一纸面口）；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2060-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2060-A', '最新 R = R2061-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3201 行 / 753138 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2061-A'))


if __name__ == '__main__':
    main()
