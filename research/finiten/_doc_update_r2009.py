import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2009.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2009-A（顶点分裂/删缩分解恒等式；朴素分裂归纳判否）.**
设 $e_0\notin\{e,f,g\}$。因 $e_0$ 不在任何 $S\subseteq\{e,f,g\}$ 中，删缩分解给 $Z_{G/S}=Z_{(G-e_0)/S}+t\,Z_{(G/e_0)/S}$；逐项代入 $\Delta=(1/t^2)(Z_{/e}Z_{/f}-ZZ_{/ef})$ 得
$$\Delta_{ef}(G)=\Delta_{ef}(G-e_0)+\tfrac1tM+\Delta_{ef}(G/e_0),\qquad \Phi_G=\Phi_{G-e_0}+\Phi_{G/e_0}+\tfrac1t\partial_gM,$$
其中 $M=A_eB_f+B_eA_f-A_\emptyset B_{ef}-B_\emptyset A_{ef}$，$A_S=Z_{(G-e_0)/S}$、$B_S=Z_{(G/e_0)/S}$。恒等式 `PROVED`。
判否：混合项 $\tfrac1t\partial_gM$ 符号不定——随机 $106$ 例中仅 $56$ 例系数级非负，$50$ 例含负系数（例：$n=6$、边表 $01,12,23,24,15,40$、$(i,j,k)=(0,1,2)$、$e_0=5$ 给 $[-2,-6,-2,12,18,10,2]$）。故 Tutte 轮定理路线上的“朴素分裂归纳”（把 $\Phi_G$ 归到 $G-e_0$ 与 $G/e_0$）失败；若要用轮定理，须让 $G-e_0$ 与 $G/e_0$ 上的正性以非逐项方式相消。
状态：恒等式 `PROVED`；朴素分裂归纳 `判否`（no-go）。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2008-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2008-A', '最新 R = R2009-A')
    ins_old = '（轮定理路线评估；R2008-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；顶点分裂删缩恒等式与朴素分裂归纳判否（$56/106$；R2009-A）')
    stats_old = '文档统计：2630 行 / 658586 B。'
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
    print('counts R2009-A', t.count('R2009-A'))

if __name__ == '__main__':
    main()
