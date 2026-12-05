import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1992.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1992-A（$\theta$ 族三路径切片闭式与全 $\theta$ 族闭合；2-和分离行列式因子化；边界不等式的导数读数与 2-和推论）.**

三路径切片：$e\in P_1$、$f\in P_2$、$g\in P_3$，$a,b,c\ge2$，三条路上的位置任意。记 $Z_m=Z_{C_m}=(1+t)^m-t^m$、$R_{p,q}=t^p(1+t)^q+t^q(1+t)^p-2t^{p+q}$，则
$$\Phi=t^{a-1}(1+t)^{a-1}D(b,c),\qquad D(b,c)=Z_{b+c}R_{b-1,c-1}+Z_{b+c-1}(R_{b-1,c}-R_{b,c-1})-Z_{b+c-2}R_{b,c}.$$
证明：2-和分解 $G=P_a\cup_{s,t}\Theta_{b,c}$（R1989-A）给 $Z_{H/S}=(1+t)^{a-s_1}Z_{b+c-s_2-s_3}-t^{a-s_1}R_{b-s_2,c-s_3}$（$s_i=[\cdot\in S]$）。纯-$H$ 括号按四个互补对 $(S,S^c)$ 展开后 $p^2$、$q^2$ 项（$p=(1+t)^{a-1}$、$q=t^{a-1}$）逐对相消，交叉项为 $pq\,D$。再令 $w=(1+t)/t$、$A=w^{b-1}$、$B=w^{c-1}$，用 $Z_m=t^m(w^m-1)$、$w-1=t^{-1}$：
$$D(b,c)=2\,t^{2b+2c-2}A(B-1)(Bw-1)(w-1)=2\,[t(1+t)]^{b-1}Z_{c-1}Z_c\ \succeq\ 0,\qquad \Phi=2\,[t(1+t)]^{a+b-2}Z_{c-1}Z_c.$$
门：$a,b,c\in[2,4]$ 全部位置 $729/729$、$a,b,c\in[2,6]$ 首位 $125/125$ 逐位精确。与 R1988-A/R1989-A/R1990-A/R1991-A 合并：$(BL)$ 对整个 $\theta$ 族成立（$e,f$ 相邻、$g\ne uw$ 的全部配置）——`PROVED`。

2-和分离因子化（`PROVED`）：$G=G_1\cup_{s,t}G_2$（$G_i$ 有内点、标记边不跨），$Z_{i,S}=Z_{G_i/S}$、$R_{i,S}=R^{st}_{G_i/S}$。同一互补对展开给
$$\Phi_G=(Z_{1,\emptyset}R_{1,e}-Z_{1,e}R_{1,\emptyset})\bigl(Z_{2,\emptyset}R_{2,fg}-R_{2,\emptyset}Z_{2,fg}+Z_{2,g}R_{2,f}-R_{2,g}Z_{2,f}\bigr)\qquad(e\in G_1;\ f,g\in G_2),$$
$$\Phi_G=2Z_{2,\emptyset}Z_{2,g}(Z_{1,e}Z_{1,f}-Z_{1,\emptyset}Z_{1,ef})+2R_{2,\emptyset}R_{2,g}(R_{1,e}R_{1,f}-R_{1,\emptyset}R_{1,ef})+(Z_{2,\emptyset}R_{2,g}+R_{2,\emptyset}Z_{2,g})(Z_{1,\emptyset}R_{1,ef}+R_{1,\emptyset}Z_{1,ef}-Z_{1,e}R_{1,f}-R_{1,e}Z_{1,f})\qquad(e,f\in G_1;\ g\in G_2).$$
门：两式各 $38/38$ 精确。$G_1$ 为树时第二式前两项消失，退化为 R1990-A 的单乘积形；R1988-A 至 R1991-A 的全部切片公式是这两式的特例。三标记边全在 $G_1$ 时 $Z^2$ 与 $R^2$ 项不相消，$\Phi_G$ 是 $(Z_{2,\emptyset},R_{2,\emptyset})$ 的二次型（未闭）。

边界不等式的导数读数：记 $p=R/Z$、$\partial_e$ 为边权导数，则 $\partial_eZ=Z_e$、$\partial_eR=R_e$，且 $\partial_ep=(ZR_e-RZ_e)/Z^2$；故 $\partial_ep\ge0$ 即 R1725-D。本条门（系数级，强于 R1725-D 的值级）：$Z_\emptyset R_e-Z_eR_\emptyset\succeq0$ 在 $120$ 个随机图全部 $643$ 条边上零违例。二阶读数
$$Z_\emptyset R_{fg}-R_\emptyset Z_{fg}+Z_gR_f-R_gZ_f=Z^2\bigl[\partial_f\partial_gp+2(\partial_g\log Z)\partial_fp\bigr]$$
在“$f$ 或 $g$ 与 $s$、$t$ 之一关联”的域上 $1708/1708$ 零违例（$ss$ $181$、$st$ $456$、$ts$ $456$、$sfree$ $615$），而两者都不关联时系数级可负（$5/1635$，例：$n=5$、边 $01,02,23,14,12,30,42,13$、$f=23$、$g=13$ 给 $[0,1,7,16,10,-4]$）——关联域是 sharp 的。

条件推论：若 $e\in G_1$ 与 $f\in G_2$ 在公共端点 $s$（或 $t$）相邻、$g\in G_2$，则上述两边界不等式成立时 $\Phi_G\succeq0$，即 $(BL)$ 对该类 2-和成立；$\theta$ 族是 $G_1$ 为路的极端情形，第二因子正是 $D(b,c)$。一般 2-连通核仍开。

引擎注记（D-314）：`b_c_structure.shift(p,s)` 在 $s<0$ 时返回原多项式（负位移为 no-op），用它实现 $t^{-1}$ 的探针实际输出 $t\Phi$；$\succeq0$ 判定不变，闭式比对须显式整除。

状态：三路径闭式与 2-和两恒等式 `PROVED`；全 $\theta$ 族 $(BL)$ `PROVED`；两边界不等式为门（一阶 $643/643$ 支撑 R1725-D，二阶域内 $1708/1708$、域外判否）；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1992 对抗审查（R1989–R1992 弧：$\theta$ 族完整闭环、2-和分离因子化与边界不等式）.**

档次：本弧给出 $\theta$ 族最后一个切片（三路径型）的闭式 $\Phi=2[t(1+t)]^{a+b-2}Z_{c-1}Z_c\succeq0$（R1992-A，$729/729$ 加 $125/125$），与 R1988-A–R1991-A 合并使 $(BL)$ 在整个 $\theta$ 族无条件成立——这是首个完整闭环的无限 $2$-连通非圈族；并把 R1988-A–R1991-A 的全部切片公式统一为 2-和分离的两条行列式型恒等式（$38/38$ 各）；边界不等式用导数读数与 R1725-D（边—连通正相关）对齐，一阶门 $643/643$ 给出其系数级形态，二阶门定位出 sharp 的关联域。
硬伤：① 一般 $2$-连通核未动——$3$-连通图没有 $2$-割，2-和路线天然不覆盖；② 三标记边全在同侧时只有二次型，无符号结论，ear 分解会大量落在此情形；③ 二阶边界不等式在“两条边都不与端点关联”时判否，因此条件推论只覆盖“相邻对落在 $2$-割端点”的配置，不覆盖全部 2-和；④ 三路径闭式的 $729/125$ 门限 $a,b,c\le6$，大参数只有符号推导、无独立引擎对撞；⑤ 与 R1725-D 的关系是“同一不等式的更强形态”，但其 RC/FKG 值级证明链不自动提升到系数级，故一阶门仍为 `PROOF_CANDIDATE` 级证据；⑥ 二次型情形下 $G_2$ 的路形状或可给出 $(1+t)^m,t^m$ 的显式代入，但未算。
升档路径：① 用耳分解把一般 $2$-连通图写成 2-和链，把“全在同侧”的二次型逐步化为对 $G_2$ 为路的一元符号问题；② 对二阶边界不等式的关联域做解析化（把 $\partial_fp$ 的因子结构写成 $Z$ 的整除），与 R1725-D 的 RC 链对接；③ 把 $\theta$ 闭式向“$\theta$ 加一条耳”的下一族推进，检验第二因子 $D$ 是否被新的耳按乘积律修饰。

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
    assert lines[6].startswith('最新 R = R1991-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    frontier = old_frontier.replace('最新 R = R1991-A', '最新 R = R1992-A')
    ins_old = '（$128/128$；R1991-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\theta$ 族三路径切片闭式 $\\Phi=2[t(1+t)]^{a+b-2}Z_{c-1}Z_c$（与 R1988-A–R1991-A 合并即全 $\\theta$ 族 $(BL)$ `PROVED`；$729/729$ 加 $125/125$）与 2-和分离两恒等式（各 $38/38$）、边界不等式一阶 $643/643$ 与二阶关联域 $1708/1708$（域外判否；R1992-A）；')
    stats_old = '文档统计：2448 行 / 622227 B。'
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
    print('counts R1992-A', t.count('R1992-A'))

if __name__ == '__main__':
    main()
