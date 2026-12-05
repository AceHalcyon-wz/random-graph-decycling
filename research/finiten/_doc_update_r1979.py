import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1979.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1979-A（三项关系 $\mathrm{T3}$ 与交叉括号 $R$：$(BL)$ 第二壳再归约；门 $656+866$、无邻接判否）.**

定义三边括号 $\mathrm{Br}(s;t_1t_2):=Z_{Y/s}Z_{Y/t_1t_2}-Z_YZ_{Y/st_1t_2}$（$s,t_1,t_2$ 互异、无环）。三项关系：
$$\mathrm{T3}:\qquad \mathrm{Br}(a;bc)+\mathrm{Br}(b;ac)-\mathrm{Br}(c;ab)\succeq0$$
（$a=uv$、$b=vw$ 相邻，$c\notin\{a,b\}$ 且 $\{a,b,c\}$ 无环）。R1978-A 的 $\tau\succeq0$ 即 $Y=X+g$、$a=e,b=f,c=g$ 的特例（此时 $\mathrm{T3}=\tau=E_1+E_2-E_3$）。门：稀疏随机 $656/656$（$n=5$–$8$）、稠密穷举 $K_5$ $110/110$、$K_6$ $420/420$、$K_6-e$ $336/336$（合 $866/866$）、$(BL)$ 配置 $253/253$。判否：去掉“$a,b$ 相邻”后 $13/503$ 反例，故相邻性是本质假设。

恒等式（PROVED）：按 $c$ 删–缩 $Z_{Y/S}=Z_{(Y-c)/S}+tZ_{Y/(S\cup\{c\})}$（$S\subseteq\{a,b\}$）给出
$$\mathrm{T3}=R+2t\,\Delta_{a,b}(Y/c),\qquad R:=Z_a^-Z_b^c+Z_b^-Z_a^c-Z^cZ_{ab}^--Z^-Z_{ab}^c,$$
上标 $-$ 在 $Y-c$ 中取 $Z$、$c$ 在 $Y/c$ 中取 $Z$；门 $402/402$ 精确。故 $\mathrm{T3}$ 由“收缩图 $Y/c$ 的 Kahn”与交叉括号 $R$ 两部分承担。

$R$ 的读数：在 $(BL)$ 配置（$Y=X+g$、$c=g$）下 $R=Z_{X/e}Z_{(X/g)/f}+Z_{X/f}Z_{(X/g)/e}-Z_{X/g}Z_{X/ef}-Z_XZ_{(X/g)/ef}$，即 $R/(Z_XZ_{X/g})=t^{-2}[P_X(e)P_{X/g}(f')+P_X(f)P_{X/g}(e')-P_X(e\wedge f)-P_{X/g}(e'\wedge f')]$——一个跨图负相关差。门：$R\succeq_{\rm coeff}0$ $402/402$（另有 $468/468$）。

状态：$\mathrm{T3}$ 恒等式与 $R$ 公式 `PROVED`；$\mathrm{T3}$ 与 $R\succeq0$ 均 `CONJECTURAL`。归约链：$(BL)\Leftarrow[\mathrm{T3}]+[\Delta(X/g)\succeq0]\Leftarrow[R\succeq0]+2[\Delta(X/g)\succeq0]$。局限：$R$ 是跨 $X$ 与 $X/g$ 的量，不是单图 $\Delta$，现有 $\Delta$ 机器不能直接套用；门只到 $n\le8$。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1979 对抗审查（三项关系 T3 与交叉括号 R）.**

档次：把 $(BL)$ 第二壳的困难进一步压到两个显式对象——收缩图的 Kahn 项 $2t\Delta_{a,b}(Y/c)$ 与跨图交叉括号 $R$，并给出 $\mathrm{T3}$ 的一般形式（相邻二边 + 无环第三边）与“无邻接”反例，界定了定理的精确假设。属路线级净增，但 $R\succeq0$ 未证。
硬伤：① $\mathrm{T3}$ 门合计 $1522$ 例全在 $n\le8$，$n\ge9$ 与多边稠密档未测；② $R$ 是跨 $X$ 与 $X/g$ 的量，概率读数含两个不同测度（$P_X$ 与 $P_{X/g}$），不能直接引用单图负相关；③ 无邻接反例只说明相邻性必要，未刻画“相邻但 $c$ 与路径纠缠”的边界；④ 恒等式只对无环三边成立，三角形情形由收缩约定排除；⑤ 库外先例未检索（查询词：random forest three-point negative correlation；Plucker relation independence polynomial；cross-graph negative association contraction）。
升档路径：① 对 $R$ 做“两图合并”表述——把 $X$ 与 $X/g$ 视为同一图在 $g$ 权重 $0/\infty$ 的两端，试写 $R$ 为 $g$ 权重方向的二阶差分；② 先证 $c$ 与路径不交的子类（此时 $R$ 可分解为两个单图量），再处理 $c$ 接 $u,v,w$ 的三种位置；③ 在 VC-3 与多重图闭合族上验 $\mathrm{T3}$，检验是否与 R1943-A/R1944-A 的机器兼容。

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
    assert lines[6].startswith('最新 R = R1978-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    assert t.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1978-A', '最新 R = R1979-A')
    gate_old = '已勘误；R1978-A）；'
    assert frontier.count(gate_old) == 1
    gate_new = ('已勘误；R1978-A）；三项关系 $\\mathrm{T3}$（相邻二边）门 $656+866$ 例零违例、'
                '去掉相邻性 $13/503$ 判否，恒等式 $\\mathrm{T3}=R+2t\\Delta_{a,b}(Y/c)$ 与交叉括号 '
                '$R\\succeq0$ 门 $402/402$，故 $(BL)\\Leftarrow[R\\succeq0]+2[\\Delta(X/g)\\succeq0]$（R1979-A）；')
    frontier = frontier.replace(gate_old, gate_new)
    stats_old = '文档统计：2244 行 / 595325 B。'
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
    print('counts R1979-A', t.count('R1979-A'), 'review', t.count('R1979 对抗审查'))


if __name__ == '__main__':
    main()
