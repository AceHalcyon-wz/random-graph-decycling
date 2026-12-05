import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1989.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1989-A（2-和森林公式；$\theta$ 族甲切片 $(BL)$ 的证明：$\Phi=t^{a-3}(1+t)^{a-3}(1+2t)Z_{C_{b+c}}R^{\rm st}_C$）.**

2-和公式（PROVED）：设 $G=G_1\cup_{s,t}G_2$（仅共享顶点 $s,t$），$R^{\rm st}_i$ 为“含 $s$–$t$ 路”的森林多项式，则
$$Z_G=Z_{G_1}Z_{G_2}-R^{\rm st}_{1}R^{\rm st}_{2},$$
理由：森林对 $(F_1,F_2)$ 的并含圈 $\iff$ 二者都含 $s$–$t$ 路。

$\theta$ 的 $Z$ 重证：取 $G_1=P_a$、$G_2=C_{b+c}$（$C=P_2\cup P_3$），$R^{\rm st}_1=t^a$、$R^{\rm st}_2=t^b(1+t)^c+t^c(1+t)^b-2t^{b+c}$，代入即得 R1986-A 的容斥式——故该式是 2-和分解，而非仅容斥。

甲切片（PROVED）：$e,f,g$ 全在 $P_1$ 上（$a\ge3$）。对 $S\subseteq\{e,f,g\}$，$s=\#S$，收缩后 $G_1=P_{a-s}$，故
$$Z_S=(1+t)^{a-s}Z_{C_{b+c}}-t^{a-s}R^{\rm st}_{C}.$$
代入纯-$H$ 括号：$X_S=(1+t)^{a-s}$ 的四项相消（路径自身 $\Phi=0$）、$R^{\rm st}$ 项因 $s$ 之和恒为 $3$ 亦相消，只剩
$$\Phi=Z_{C_{b+c}}\,R^{\rm st}_{C}\big[P(0,3)-P(1,2)\big],\qquad P(i,j)=t^{a-i}(1+t)^{a-j}+t^{a-j}(1+t)^{a-i},$$
且 $P(0,3)-P(1,2)=t^{a-3}(1+t)^{a-3}(1+2t)$。故
$$\Phi=t^{a-3}(1+t)^{a-3}(1+2t)\,Z_{C_{b+c}}\,R^{\rm st}_{C},\qquad R^{\rm st}_C=t^b(1+t)^c+t^c(1+t)^b-2t^{b+c}.$$
非负性：$Z_C\succeq0$；$R^{\rm st}_C\succeq0$ 逐系数——$b=c$ 时 $R^{\rm st}_C=2t^b[(1+t)^b-t^b]$；$b<c$ 时 $R^{\rm st}_C=t^b[(1+t)^c+t^{c-b}(1+t)^b-2t^{c-b}]$，$j=c-b$ 处系数 $C(c,b)-2\ge0$，其余非负。故 **$(BL)$ 对甲切片的一切 $\Theta(a,b,c)$（$a\ge3$、$b,c\ge2$）成立**。

门：$a,b,c\in[3,6]$ 全部 $64$ 例闭式逐位精确（含 $b=c$ 与 $b\ne c$）；与 R1988-A 的商例一致（如 $(4,3,3)$：$2t^4(1+t)(1+2t)Z_{C_3}$）。

状态：2-和公式、$\theta$ 的 $Z$ 重证、甲切片闭式与非负性 `PROVED`。局限：乙切片（$g$ 在 $P_2/P_3$）未覆盖；更高圈秩未覆盖；2-和公式的“$R^{\rm st}$”对一般 $G_i$ 无闭式，需逐族计算。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1988-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1988-A', '最新 R = R1989-A')
    ins_old = 'R1988-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '2-和森林公式与 $\\theta$ 族甲切片 $(BL)$ 的证明 $\\Phi=t^{a-3}(1+t)^{a-3}(1+2t)Z_{C_{b+c}}R^{\\rm st}_C$（R1989-A）；')
    stats_old = '文档统计：2396 行 / 616527 B。'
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
    print('counts R1989-A', t.count('R1989-A'))


if __name__ == '__main__':
    main()
