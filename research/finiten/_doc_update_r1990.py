import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1990.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1990-A（$\theta$ 族乙切片的证明：$\Phi=t^{a-2}(1+t)^{a-2}[Z_{C_{b+c}}R_{b-1,c}+R_{b,c}Z_{C_{b-1+c}}]\succeq0$）.**

设 $e,f$ 在 $P_1$ 上、$g$ 在 $P_2$ 上（另一端由 $b\leftrightarrow c$ 对称）。对 $S\subseteq\{e,f,g\}$ 记 $s=\#(S\cap\{e,f\})$、$e_g=[g\in S]$；2-和分解（R1989-A）给 $G_1=P_{a-s}$、$G_2=C_{(b-e_g)+c}$，故
$$Z_S=(1+t)^{a-s}U_{e_g}-t^{a-s}V_{e_g},\qquad U_j=Z_{C_{b-j+c}},\quad V_j=R_{b-j,c}.$$
代入纯-$H$ 括号，用三个恒等式
$$2X_1^2-2X_0X_2=0,\quad 2Y_1^2-2Y_0Y_2=0,\quad X_0Y_2+X_2Y_0-2X_1Y_1=t^{a-2}(1+t)^{a-2}$$
（$X_s=(1+t)^{a-s}$、$Y_s=t^{a-s}$），得
$$\Phi=t^{a-2}(1+t)^{a-2}\big[U_0V_1+V_0U_1\big]=t^{a-2}(1+t)^{a-2}\big[Z_{C_{b+c}}R_{b-1,c}+R_{b,c}Z_{C_{b-1+c}}\big].$$
非负性：$Z_C\succeq0$ 显然，$R_{b,c}\succeq0$ 由 R1989-A 的逐系数证明（$b,c\ge2$ 保证 $b-1\ge1$），故 $\Phi\succeq0$。

合并 R1989-A：**$(BL)$ 对一切 $\Theta(a,b,c)$（$a,b,c\ge2$）且 $(e,f)$ 落在同一条路径内、$g$ 任意的情形成立**（甲：$g$ 在对所在路径，需 $a\ge3$；乙：$g$ 在其余路径）。门：$a,b,c\in[2,6]$ 共 $125$ 例乙切片闭式逐位精确。

仍开：$(u,v,w)$ 在支点处“跨路径”的相邻对（$e$ 在 $P_1$、$f$ 在 $P_2$）——R1986-A 的族门含此类且零违例，但 2-和代入后 $X_1U_0+X_0U_1-2X_0U_0$ 一类括号不再自动消去，需新的正性论证。

状态：乙切片闭式与非负性 `PROVED`；跨路径对的开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1989-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1989-A', '最新 R = R1990-A')
    ins_old = 'R1989-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\theta$ 族乙切片 $(BL)$ 的证明 $\\Phi=t^{a-2}(1+t)^{a-2}[Z_{C_{b+c}}R_{b-1,c}+R_{b,c}Z_{C_{b-1+c}}]$（门 $125/125$，R1990-A）；')
    stats_old = '文档统计：2416 行 / 618672 B。'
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
    print('counts R1990-A', t.count('R1990-A'))


if __name__ == '__main__':
    main()
