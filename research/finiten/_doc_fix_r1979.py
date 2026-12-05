import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_fix_r1979.md'

NEW_BLOCK = r'''**R1979-A（三项关系 $\mathrm{T3}$ 与混合 $\tau$ 的精确差；$\mathrm{T3}$ 门 $656+866$、无邻接判否）.**

定义三边括号 $\mathrm{Br}(s;t_1t_2):=Z_{Y/s}Z_{Y/t_1t_2}-Z_YZ_{Y/st_1t_2}$（$s,t_1,t_2$ 互异、无环）与全-$Y$ 三项式
$$\mathrm{T3}:=\mathrm{Br}(a;bc)+\mathrm{Br}(b;ac)-\mathrm{Br}(c;ab)$$
（$a=uv$、$b=vw$ 相邻，$c\notin\{a,b\}$、$\{a,b,c\}$ 无环）。门：稀疏随机 $656/656$（$n=5$–$8$）、稠密穷举 $K_5$ $110/110$、$K_6$ $420/420$、$K_6-e$ $336/336$（合 $866/866$）。判否：去掉“$a,b$ 相邻”后 $13/503$ 反例，相邻性不可去。

恒等式（PROVED）：记 $X=Y-c$，$\tau$ 为 R1977-A 的混合 $x$-系数（$=E_1+E_2-E_3$，R1978-A）。按 $c$ 删–缩 $Z_{Y/S}=Z_{(Y-c)/S}+tZ_{Y/(S\cup\{c\})}$（$S\subseteq\{a,b\}$）给出
$$\mathrm{T3}=\tau+2t\,\Delta_{a,b}(Y/c)$$
（门 $250/250$ 精确）。故 $\mathrm{T3}\succeq0$ 是 $[\tau\succeq0]+[\Delta(Y/c)\succeq0]$ 的推论，而不是 $\tau$ 的来源；反向 $\tau=\mathrm{T3}-2t\Delta$ 两项同号，$\mathrm{T3}$ 门对 $\tau$ 的符号无信息——本条的净增是“$\mathrm{T3}$ 门的定性”与下面的跨图读数，而非新归约。

$\tau$ 的跨图读数（PROVED）：在 $(BL)$ 配置（$Y=X+g$、$c=g$）下
$$\tau=Z_{X/e}Z_{(X/g)/f}+Z_{X/f}Z_{(X/g)/e}-Z_{X/g}Z_{X/ef}-Z_XZ_{(X/g)/ef},$$
故 $\tau/(Z_XZ_{X/g})=t^{-2}[P_X(e)P_{X/g}(f')+P_X(f)P_{X/g}(e')-P_X(e\wedge f)-P_{X/g}(e'\wedge f')]$：$\tau\succeq0$ 是一个跨图负相关差，涉及两个不同测度（$P_X$ 与 $P_{X/g}$）。

状态：$\mathrm{T3}=\tau+2t\Delta$ 与 $\tau$ 的跨图读数 `PROVED`；$\tau\succeq0$ 仍 `CONJECTURAL`（与 R1978-A 同一目标，只换载体）。归约链不变：$(BL)\Leftarrow[\tau\succeq0]+[\Delta(X/g)\succeq0]$。局限：跨图量不能直接套用单图 $\Delta$ 机器；门只到 $n\le8$。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

OLD_HEAD = '**R1979-A'
OLD_TAIL = '(14 行，1879 B)'

S0_OLD = (r'三项关系 $\mathrm{T3}$（相邻二边）门 $656+866$ 例零违例、去掉相邻性 $13/503$ 判否，'
          r'恒等式 $\mathrm{T3}=R+2t\Delta_{a,b}(Y/c)$ 与交叉括号 $R\succeq0$ 门 $402/402$，'
          r'故 $(BL)\Leftarrow[R\succeq0]+2[\Delta(X/g)\succeq0]$（R1979-A）；')
S0_NEW = (r'三项关系 $\mathrm{T3}$（相邻二边）门 $656+866$ 例零违例、去相邻性 $13/503$ 判否，'
          r'恒等式 $\mathrm{T3}=\tau+2t\Delta_{a,b}(Y/c)$（$250/250$）说明 $\mathrm{T3}$ 门只是 $\tau\succeq0$ 的相容读数，'
          r'$\tau$ 的跨图读数 $\tau/(Z_XZ_{X/g})=t^{-2}[P_X(e)P_{X/g}(f^{\prime})+P_X(f)P_{X/g}(e^{\prime})-P_X(e\wedge f)-P_{X/g}(e^{\prime}\wedge f^{\prime})]$（R1979-A）；')

RV_OLD = (r'档次：把 $(BL)$ 第二壳的困难进一步压到两个显式对象——收缩图的 Kahn 项 $2t\Delta_{a,b}(Y/c)$ 与跨图交叉括号 $R$，'
          r'并给出 $\mathrm{T3}$ 的一般形式（相邻二边 + 无环第三边）与“无邻接”反例，界定了定理的精确假设。'
          r'属路线级净增，但 $R\succeq0$ 未证。')
RV_NEW = (r'档次：给出全-$Y$ 三项式与混合 $\tau$ 的精确差 $\mathrm{T3}=\tau+2t\Delta_{a,b}(Y/c)$（$250/250$），'
          r'从而把 $\mathrm{T3}$ 门定性为 $\tau\succeq0$ 的相容读数（$656+866$ 零违例、无邻接 $13/503$ 反例界定假设），'
          r'并给出 $\tau$ 的跨图概率读数。属恒等式级净增；$\tau\succeq0$ 未证。')

RV2_OLD = (r'升档路径：① 对 $R$ 做“两图合并”表述——把 $X$ 与 $X/g$ 视为同一图在 $g$ 权重 $0/\infty$ 的两端，试写 $R$ 为 $g$ 权重方向的二阶差分；'
           r'② 先证 $c$ 与路径不交的子类（此时 $R$ 可分解为两个单图量），再处理 $c$ 接 $u,v,w$ 的三种位置；'
           r'③ 在 VC-3 与多重图闭合族上验 $\mathrm{T3}$，检验是否与 R1943-A/R1944-A 的机器兼容。')
RV2_NEW = (r'升档路径：① 把 $X$ 与 $X/g$ 视为同一加权图在 $g$ 权重 $0/\infty$ 的两端，试写 $\tau$ 为 $g$ 权重方向的二阶差分（若能写成单图二阶差分，则可用现有 $\Delta$ 机器）；'
           r'② 先证 $\tau$ 在 $c$（即 $g$）与路径不交的子类，此时跨图读数的四项可分成两个单图量；'
           r'③ 在 VC-3 与多重图闭合族上验 $\tau$ 的跨图读数，检验与 R1943-A/R1944-A 的兼容性。')


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    i0 = t.index(OLD_HEAD)
    i1 = t.index(OLD_TAIL) + len(OLD_TAIL)
    assert i1 > i0
    bl = bb = 0
    for _ in range(30):
        blk = NEW_BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = NEW_BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    # replace block: keep the trailing structure (block ends before the blank line after annotation)
    t = t[:i0] + blk.rstrip('\n') + t[i1:]
    for a, b in ((S0_OLD, S0_NEW), (RV_OLD, RV_NEW), (RV2_OLD, RV2_NEW)):
        assert t.count(a) == 1, a[:40]
        t = t.replace(a, b)
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    stats_old = '文档统计：2264 行 / 598883 B。'
    assert t.count(stats_old) == 1
    t = t.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    for _ in range(40):
        tt = t.replace('@@L@@', str(L)).replace('@@B@@', str(B))
        L2 = tt.count('\n') + 1
        B2 = len(tt.encode('utf-8'))
        if (L2, B2) == (L, B):
            break
        L, B = L2, B2
    t = tt
    assert '@@' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))
    print('annotation', bl, bb)


if __name__ == '__main__':
    main()
