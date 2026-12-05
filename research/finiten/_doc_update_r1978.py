import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1978.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1978-A（$(1,2)$-集负相关 $\mathrm{SNC}_{12}$ 与 $\tau=E_1+E_2-E_3$：R1977-A 的 $D_1$ 判否系退化样本，勘误并升级）.**

勘误：R1977-A 的“$D_1\succeq0$ 假 $24/342$”未剔除 $g=uw$（三角闭合边）的退化样本。在 $(BL)$ 定义域（$g\ne uw$）上 $E_1:=Z_{X/e}Z_{X/fg}-Z_XZ_{X/efg}\succeq0$ 成立（$475/475$ 与 $397/397$ 两批独立），同理 $E_2:=Z_{X/eg}Z_{X/f}-Z_XZ_{X/efg}$（$397/397$）与 $E_3:=Z_{X/g}Z_{X/ef}-Z_XZ_{X/efg}$（$330/330$）皆非负。一般三边测试中全部 $22$ 次失败恰为三角形样本（$22/22$），无环样本 $0/570$：失败来自收缩约定（三角集含环，$Z_{Y/abc}$ 应为 $0$ 而收缩给非零），不是命题本身失败。

恒等式（PROVED）：三项同为 $(1,2)$ 集括号，且
$$\tau_{ef;g}=E_1+E_2-E_3$$
（$330/330$ 精确）。故 $\tau\succeq0\iff E_1+E_2\succeq E_3$：第二壳由“四单项相消”精确改写为“三个同族括号的三项关系”，每一项属同一猜想。

新猜想（$\mathrm{SNC}_{12}$，$(1,2)$-集负相关）：对任意图 $Y$ 与任意无环三边集 $\{a,b,c\}$，
$$Z_{Y/a}Z_{Y/bc}-Z_YZ_{Y/abc}\succeq_{\rm coeff}0 .$$
门：$n=4$–$7$ 随机 $724/724$、$n=7$–$8$ 随机 $294/294$，合计 $1018/1018$ 零违例；三角形样本 $79/79$ 失败（约定伪影，见上）。$\vert S\vert=\vert T\vert=1$ 的 $\mathrm{SNC}$ 即 Kahn $k=2$，故 $\mathrm{SNC}_{12}$ 与主靶同型（只涉及三边），不得当作更弱的目标。

推论：$(BL)\Leftarrow[\mathrm{SNC}_{12}]+[E_1+E_2\succeq E_3]+[\Delta(X/g)\succeq0]$。状态：勘误、恒等式、三项分解 `PROVED`；$\mathrm{SNC}_{12}$ 与三项关系 `CONJECTURAL`。局限：全部门为 $n\le8$ 稀疏档随机样本，稠密档与 $n\ge9$ 未测；三项关系可能严格难于 $\mathrm{SNC}_{12}$。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1978 对抗审查（$(1,2)$-集负相关与三项分解）.**

档次：把第二壳的“四单项相消”精确改写为“三个同族 $(1,2)$ 括号的三项关系”$\tau=E_1+E_2-E_3$，并给出可独立陈述的系数级猜想 $\mathrm{SNC}_{12}$（门 $1018/1018$）；同时勘误 R1977-A 的 $D_1$ 判否（退化样本伪影）。属目标重构级净增，但 $\mathrm{SNC}_{12}$ 与三项关系均未证。
硬伤：① $\mathrm{SNC}_{12}$ 只在 $n\le8$ 稀疏档随机门（$1018$ 例），稠密档与 $n\ge9$ 未测；② 三角形样本 $79/79$ 全失败说明该族必须带“无环”条件，事件约定与收缩约定的差别未形式化；③ $E_1+E_2\succeq E_3$ 可能严格难于 $\mathrm{SNC}_{12}$，未见降档路径；④ $\vert S\vert=\vert T\vert=1$ 的 $\mathrm{SNC}$ 即 Kahn，故本猜想与主靶同型，不能视为“更弱的目标”；⑤ 库外先例未定向检索（查询词：negative correlation random forest set version；independence polynomial contraction supermodularity；matroid negative dependence sets）。
升档路径：① 先证“第三边远离三角形”子类（$a,b$ 相邻且 $c$ 不与 $u,w$ 相交），载体应是两森林对的显式注入；② 把 $E_1+E_2\succeq E_3$ 写成单一 Plücker 型括号并寻找符号反转配对；③ 在多重图与核为 VC-3 的类上验 $\mathrm{SNC}_{12}$，与 R1944-A/R1943-A 的闭合族对接。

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
    assert lines[6].startswith('最新 R = R1977-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    assert t.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1977-A', '最新 R = R1978-A')
    gate_old = '而 $D_1/D_2$ 两条自然括号各自非负判否（R1977-A）；'
    assert frontier.count(gate_old) == 1
    gate_new = ('项分解 $\\tau=E_1+E_2-E_3$ 与 $(1,2)$-集负相关 $\\mathrm{SNC}_{12}$ 门 $1018/1018$'
                '（无环三边；R1977-A 的 $D_1$ 判否系 $g=uw$ 退化样本，已勘误；R1978-A）；')
    frontier = frontier.replace(gate_old, gate_new)
    stats_old = '文档统计：2224 行 / 591922 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    # review wording fix (R1977 review: the failing bracket is the exchange one)
    assert t.count('的两条自然括号各自非负') == 1
    t = t.replace('的两条自然括号各自非负', '的交换型括号各自非负')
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
    print('counts R1978-A', t.count('R1978-A'), 'review', t.count('R1978 对抗审查'))


if __name__ == '__main__':
    main()
