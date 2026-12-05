import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1993.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1993-A（路径侧 2-和定理：任意第二侧的 $(BL)$ 乘积闭式）.**
设 $G=P_a\cup_{s,t}G_2$ 是 $s$–$t$ 路径 $P_a$（$a$ 条边全在路径上）与任意含终端 $s,t$ 的图 $G_2$ 的 2-和，$e,f$ 是 $P_a$ 的相邻两边（公共内点 $v\notin\{s,t\}$），$g\ne uw$ 为任一第三边。记 $Z_2=Z_{G_2}$、$R_2=R^{st}_{G_2}$，则
$$g\in P_a:\quad \Phi_G=(1+2t)\,[t(1+t)]^{a-3}\,Z_2R_2;$$
$$g\in G_2:\quad \Phi_G=t^{a-2}(1+t)^{a-2}\,(Z_2R_{2,g}+R_2Z_{2,g}),$$
其中 $Z_{2,g}=Z_{G_2/g}$、$R_{2,g}=R^{st}_{G_2/g}$。两式均与 $e,f,g$ 在各自侧内的位置无关，且因子逐项非负，故 $(BL)$ 对一切这样的 $G$ 成立。
证明：对 $S\subseteq\{e,f,g\}$ 用 2-和公式 $Z_{H/S}=(1+t)^{a-s_1}Z_{2,S_2}-t^{a-s_1}R_{2,S_2}$（$s_1=\#(S\cap E(P_a))$；R1989-A）代入纯-$H$ 括号，按四个互补对展开；路径侧 $Z_{1,S}=(1+t)^{a-\vert S\vert}$、$R_{1,S}=t^{a-\vert S\vert}$。情形 (i)：$Z^2$ 与 $R^2$ 项因 $\vert S\vert+\vert S^c\vert=3$ 为常数而与 $\sum\varepsilon=0$ 相消，混合和 $\sum\varepsilon(z_{1,S}r_{1,S^c}+r_{1,S}z_{1,S^c})=-(1+2t)t^{a-3}(1+t)^{a-3}$，故 $\Phi=-Z_2R_2\cdot$ 混合和。情形 (ii)：$\vert S_1\vert+\vert S_1^c\vert=2$ 使 $Z^2$、$R^2$ 项同样相消，交叉四项合并后两项各给 $+t^{a-2}(1+t)^{a-2}$。
门：$G_2$ 取随机图（$n_2=3$–$6$，非圈、含稠密例），$a\in[3,7]$，全部位置：(i) $1216/1216$、(ii) $1114/1114$ 逐位精确。$G_2=C_{b+c}$ 时退化为 R1989-A（甲）与 R1990-A（乙）；三路径型（R1992-A）是 $G_2=\Theta_{b,c}$ 的特例。
剩余缺口：三标记边全在 $G_2$ 内时路径侧无标记，本定理不适用——此即“无标记 2-和延拓”问题（随机门 $135/135$ 零违例、无证明）；$e,f$ 在端点 $s$ 相接（$e$ 为路径首边、$f\in G_2$ 接 $s$）时由 R1992-A 的第一因子化化为 $D_2(G_2)$，其中 $f$ 与 $s$ 关联，落在 $D_2$ 的关联域内。
状态：(i)(ii) `PROVED`（任意 $G_2$）；路径侧族的 $(BL)$ 除“三标记边全在 $G_2$”外 `PROVED`；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1993 对抗审查（路径侧 2-和定理）.**

档次：把 $\theta$ 族的全部闭式提升为“路径＋任意第二侧”的结构定理（两条乘积公式、位置无关），首次让 $(BL)$ 在一个第二侧任意的无限 2-和族上无条件成立；证明只依赖已证的 2-和森林公式。属结构定理级净增。
硬伤：① 第二侧无标记的延拓仍是缺口（随机门 $135/135$ 无证明），耳分解会反复落在此情形；② $e,f$ 跨侧只在端点相接，此时依赖 $D_2$ 的关联域（仍为门，$1708/1708$）；③ 路径侧必须是“全边在 $s$–$t$ 路上”的树——一般树侧 $R_{T/S}=t^{\ell-\vert S\cap P_{st}\vert}$ 不定常，乘积相消失败；④ 门限于 $a\le7$、$n_2\le6$，大参数只有符号推导；⑤ 二圈/多重边（$a=2$ 与平行边）未覆盖。
升档路径：① 无标记延拓：把 $\Phi_G=z^2A-zrB+r^2C$ 在 $z=(1+t)^m,r=t^m$ 上的符号问题化为一元多项式判定，先攻耳为路的情形；② 一般树侧：按 $S\cap P_{st}$ 分层求和，检验是否仍有相消；③ 与 R1725-D 的随机簇链对接，把 $D_2$ 的关联域提升为证明。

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
    assert lines[6].startswith('最新 R = R1992-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    frontier = old_frontier.replace('最新 R = R1992-A', '最新 R = R1993-A')
    ins_old = '（域外判否；R1992-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '路径侧 2-和定理：任意第二侧 $G_2$ 上 $\\Phi_G=(1+2t)[t(1+t)]^{a-3}Z_2R_2$（$g$ 在路径）与 $\\Phi_G=t^{a-2}(1+t)^{a-2}(Z_2R_{2,g}+R_2Z_{2,g})$（$g$ 在 $G_2$），位置无关（$1216/1216$、$1114/1114$；R1993-A）；')
    stats_old = '文档统计：2477 行 / 628147 B。'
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
    print('counts R1993-A', t.count('R1993-A'))

if __name__ == '__main__':
    main()
