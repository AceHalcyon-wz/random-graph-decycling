import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1991.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1991-A（圈 $\times$ 路的 Plücker 型恒等式与 $\theta$ 族跨路径对的闭式；三路径型判否）.**

恒等式（PROVED）：对 $1\le j<b$、$c\ge1$，
$$Z_{C_{b+c}}R_{b-j,c}-R_{b,c}Z_{C_{b-j+c}}=t^{b-j}(1+t)^{b-j}\,Z_{C_j}\,Z_{C_c}^{2}.$$
证明：令 $w=(1+t)/t$，则 $Z_{C_n}=t^n(w^n-1)$、$R_{p,q}=t^{p+q}(w^q+w^p-2)$，代入后左端 $=t^{2b-j+2c}(w^b-w^{b-j})(w^c-1)^2$，即得。门：$b=3$–$7$、$c=1$–$7$、全部 $j$ 共 $140/140$ 逐位精确。特别地左端 $\succeq0$（这也是 R1989/R1990 两处非负性的统一来源）。

跨路径对（$e\in P_1$、$f\in P_2$，$b\ge3$）：2-和模型给 $Z_S=X_{s_1}U_{s_2}-Y_{s_1}V_{s_2}$（$s_1$ 计 $S$ 中 $P_1$ 边、$s_2$ 计 $S$ 中 $P_2$ 边）。代入后中间项相消，得
$$\Phi=(U_0V_1-U_1V_0)(X_0Y_2-X_2Y_0)\ \ (g\in P_1),\qquad \Phi=(U_0V_2-U_2V_0)(X_0Y_1-X_1Y_0)\ \ (g\in P_2),$$
由恒等式与 $X_0Y_2-X_2Y_0=t^{a-2}(1+t)^{a-2}(1+2t)$、$X_0Y_1-X_1Y_0=t^{a-1}(1+t)^{a-1}$：
$$\Phi=t^{a+b-3}(1+t)^{a+b-3}(1+2t)\,Z_{C_c}^{2}\qquad(g\in P_1\ \text{或}\ P_2).$$
门：$a,b,c\in[3,6]$ 两子类共 $128/128$ 逐位精确。故 $(BL)$ 在“对跨路径、$g$ 在对的某一路径上”的 $\theta$ 情形成立。

判否（三路径型）：$g$ 在第三条路径（$e,f,g$ 分居三条路径）时，上述模型须同时缩短 $P_3$（$c\mapsto c-1$），朴素代入 $2t^{a+b-2}(1+t)^{a+b-2}Z_{C_c}^2$ 在 $64/64$ 例失败（$a,b,c\in[3,6]$）。该型的正性仍只有 R1986-A 的族门（$2322$ 例零违例）。

状态：恒等式与跨路径两子类 `PROVED`；三路径型开。局限：$b=2$ 的跨路径退化（两条 $P_2$ 边全缩后成哑铃）未处理。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1990-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1990-A', '最新 R = R1991-A')
    ins_old = 'R1990-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '圈 $\\times$ 路 Plücker 恒等式 $Z_{C_{b+c}}R_{b-j,c}-R_{b,c}Z_{C_{b-j+c}}=t^{b-j}(1+t)^{b-j}Z_{C_j}Z_{C_c}^2$（$140/140$）与 $\\theta$ 跨路径闭式（$128/128$；R1991-A）；')
    stats_old = '文档统计：2432 行 / 620327 B。'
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
    print('counts R1991-A', t.count('R1991-A'))


if __name__ == '__main__':
    main()
