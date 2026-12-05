import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1982b.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1982-A（$\Phi$ 的三事件概率形、森林上恒零与 $n=9$–$10$ 对抗门）.**

记 $s=\#S$；由 $h_S=Z_{H/S}=t^{-s}P(S\subseteq F)Z_H$（森林测度 $\propto t^{f}$，$f$ 为边数）与 R1981-A 的纯-$H$ 括号，
$$\frac{\Phi}{Z_H^2}=t^{-3}\Big[P(e)P(f\wedge g)+P(f)P(e\wedge g)-P(g)P(e\wedge f)-P(e\wedge f\wedge g)\Big],$$
即 $(BL)\iff$ 该三事件不等式对一切 $t>0$ 成立。

森林上恒零（PROVED）：若 $H$ 为森林，则 $Z_H=(1+t)^{n-1}$、$Z_{H/S}=(1+t)^{n-1-s}$，四项同为 $(1+t)^{2n-5}$，故 $\Phi\equiv0$；门：随机树 $n=5$–$9$、$200/200$ 精确。故 $(BL)$ 的正性完全由圈驱动，与 R1846-A 的树闭式相容。

对抗门：$n=9$–$10$、$m\le13$ 随机 $307/307$ 零负（累计 $\Phi/\mathrm{T3}$ 门 $656+866+364+307=2193$ 例零违例）。

测度普遍性判否：三事件不等式对一般测度不成立——独立事件取 $p=q=0.1$、$r=0.5$ 时左端 $=0.002-0.125-0.005<0$；与 R1979-A 的“无邻接 $13/503$ 反例”一致，说明森林结构与 $e,f$ 相邻性都是本质的，$(BL)$ 不是一般概率不等式。

状态：概率形与森林恒零 `PROVED`；三事件不等式（即 $\Phi\succeq0$）`CONJECTURAL`。局限：概率形仍含联合事件 $P(e\wedge f\wedge g)$，未见可用的 FKG/正关联（方向相反）；门只到 $n\le10$ 稀疏档。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1981-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1981-A', '最新 R = R1982-A')
    ins_old = 'R1981-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$(BL)$ 的三事件概率形 $\\Phi/Z_H^2=t^{-3}[P(e)P(f\\wedge g)+P(f)P(e\\wedge g)-P(g)P(e\\wedge f)-P(e\\wedge f\\wedge g)]$、森林上 $\\Phi\\equiv0$、$n=9$–$10$ 对抗门 $307/307$（R1982-A）；')
    stats_old = '文档统计：2290 行 / 602254 B。'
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
    print('counts R1982-A', t.count('R1982-A'))


if __name__ == '__main__':
    main()
