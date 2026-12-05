import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1917.md'

R1917 = r'''**R1917-A（孪生族的两级塌缩定理：$\Delta$ 与 $\Phi$ 的 $\lambda$ 指数律；PROVED）.**
设 $H=K_{m,n}$（$m\ge3$），盖侧 $A$（$\vert A\vert=m$），外侧 $B$ 为 $n$ 个邻域全为 $A$ 的孪生点，终端 $u,v,w\in A$ 互异，$g=(x,b)$（$x\in A$、$b\in B$），$\lambda=1+mt$。则
$$\Delta(H)=\lambda^{2n-2m+4}Q_\Delta(n,t),\qquad \Phi(H,g)=\lambda^{2n-2m+3}Q_\Phi(n,t),$$
$Q_\Delta,Q_\Phi\in\mathbb Z[n,t]$；$m=3,4,5,6$ 上指数精确（无额外 $\lambda$ 因子；显式闭式见 R1907-A/R1910-A/R1911-A/R1912-A 与本条 R1917-B）。
机制（两级塌缩，全部用 R1909-A 的 $\mathrm{Bell}(m)$ 转移）：$c(H)=e_AM^n$，$c(H/g)=(e_AF_x)M^{n-1}$，$M=\lambda I+N_A$，$N_A=\sum_{\vert T\vert\ge2,\ T\ \text{横截}}t^{\vert T\vert}J_T$，$N_A^m=0$；每个 $N_A$ 项至少并两块，故 $v_j:=e_AN_A^j$ 支撑在 $\le m-j$ 块的分拆上，于是 $v_{m-1}$ 支撑在单块（纯 $D$ 型）、$v_{m-2}$ 支撑在 $\le2$ 块（$A$ 分量 $0$）；$e_AF_x=\sum_{U\subseteq A\setminus\{x\}}t^{\vert U\vert}e_{xU}$（$e_{xU}$ 有 $m-\vert U\vert$ 块），故 $w_{m-1}:=(e_AF_x)N_A^{m-1}$ 纯 $D$、$w_{m-2}$ 的 $A$ 分量为 $0$。五型端坍缩为 $Q(D)=0$ 与 $\mathrm{polar}_Q(D,c)=-A(c)$（$D=(0,0,0,0,1)$，$A(c)$ 为 $c$ 的 $A$ 分量）。代入双重展开：$\Delta$ 的 $i+j=2m-2$ 层为 $Q(v_{m-1})=0$、$i+j=2m-3$ 层为 $-2A(v_{m-2})=0$；$\Phi$ 的 $(m-1,m-1)$ 层为 $B(D,D)=0$、$2m-3$ 层为 $-A(w_{m-2})-A(v_{m-2})=0$。故最低 $\lambda$ 幂分别为 $\lambda^{2n-2m+4}$ 与 $\lambda^{2n-2m+3}$。
读法：塌缩在幂零分级的顶端（$N_A^{m-1}$ 把全分离压成单块 $D$），不是底端；门中 $B_{ij}\neq0$ 对 $i+j\le2m-5$ 全部成立（$m=4$ 的十对全非零），故不存在逐 $(i,j)$ 项的消失证明，两级相消是唯一机制。
推论：R1907-A/R1910-A/R1911-A/R1912-A 的指数律 $(1+mt)^{2n-2m+4}$ 由逐 $m$ 核验升为对一切 $m\ge3$ 成立；$(BL)$ 侧的指数律 $2n-2m+3$ 为新结论，$\Phi$ 与 $\Delta$ 的 $\lambda$ 幂恰差一（因 $c(H/g)$ 带 $M^{n-1}$）。

**R1917-B（$(BL)$ 在 $K_{5,n}$ 与 $K_{6,n}$ 全族；PROVED-闭式）.**
三类 $x$ 的形状（$\lambda=1+mt$，$m=5,6$）：$x\in\{u,w\}$ 给 $\Phi=t\lambda^{2n-2m+3}P_{m,u}$，$\deg_tP=4m-9$，$P(0)=1$；$x=v$ 给 $\Phi=2t^2(n-1)\lambda^{2n-2m+3}P_{m,v}$，$\deg_tP=4m-10$，$P(0)=1$；$x\in Z$（$m\ge4$ 的其余盖点，$K_{5,n}$ 有两个、$K_{6,n}$ 有三个）给 $\Phi=2t^2\lambda^{2n-2m+3}P_{m,z}$，$\deg_tP=4m-10$，$P(0)=n$。全部 $P$ 的系数在 $n\ge1$ 上非负；$P_{m,z}$ 按 $t$ 幂合并前含负整数项，合并后的 $n$-系数非负（$m=5$：$t$ 系数 $31n-1$，$t^5$ 系数 $13923n-325$）。完整式由 `research/finiten/Kmn_BL.py` 复跑输出（`logs/K5n_BL.log`、`logs/K6n_BL.log`）；$m=5$、$x=v$ 一例：
$$\Phi=2t^2(n-1)\lambda^{2n-7}\big(625n^5t^{10}+4500n^4t^9+775n^4t^8+13250n^3t^8+4720n^3t^7+419n^3t^6+19900n^2t^7+10950n^2t^6+1988n^2t^5+119n^2t^4+15189nt^6+11414nt^5+3160nt^4+382nt^3+17nt^2+4700t^5+4505t^4+1688t^3+310t^2+28t+1\big).$$
故 $(BL)$ 在全 $K_{5,n}$（$n\ge5$ 为 $5$-连通）与全 $K_{6,n}$（$n\ge6$ 为 $6$-连通）上系数级成立。总 $t$-次数三类一致：$\deg_t\Phi=2n+2m-5=\deg_t\Delta(K_{m,n})-1$。

**R1917-C（门与一般 VC-3 的系数级 $(BL)$ 扫描）.**
门一（闭式对撞）：$m=5$ 的 $x=0..4$ 与 $m=6$ 的 $x=0..5$，在 $n=1,2,3$ 上符号式与子集枚举引擎逐系数相等，$33/33$。门二（指数律与正性）：$n=1..20$ 上 $\lambda^{2n-2m+3}$ 整除 $\Phi$ 而 $\lambda^{2n-2m+4}$ 不整除，商系数全非负（$11$ 例全过）；对 $n\ge m-1$ 的商作 $n$-插值（$m=5$ 用 $n=4..15$、$m=6$ 用 $n=5..16$，插值点数超过 $n$-次数上界 $2m-2$），$n=1+s$ 下系数全非负，故 $\Phi\succeq_{\rm coeff}0$ 对一切 $n\ge m-1$ 成立；$n\le m-2$ 的有限档由门一与直接核验覆盖。落盘 `decycling_results/bl_twin_family.json`；脚本 `Kmn_BL.py`、`Kmn_BL_exact.py`、`Kmn_BL_parser.py`、`Kmn_BL_grading.py`。
门三（一般 VC-3 的系数级 $(BL)$）：对 R1908-B 的 $24$ 个 $(x,S,uw)$ 型乘 $155$ 个剖面（$a+b+c+d\le6$ 全枚举加四个含 $4$ 的档）共 $3720$ 次精确求值，$\Phi$ 的负系数计数 $0$；符号侧与子集枚举引擎在 $6$ 个剖面（含 $(2,2,2,2)$）逐系数相等。故 R1908-B 记的“$x=v$、$S=\{u,v,w\}$ 括号含负系数”不传递到 $\Phi$ 本身；一般 VC-3 的系数级 $(BL)$ 在该窗口零违例但仍无证明，状态 `COMPUTATIONALLY_VERIFIED`。
与旧结论的关系：把 R1908-B 的“仍开”收窄为“窗口内零违例”，把 R1907/R1910/R1911/R1912 的指数律升为一般 $m$ 定理，并给 $(BL)$ 新增 $K_{5,n}$、$K_{6,n}$ 两个无穷族的系数级结论；主靶（一般图 $\Delta\succeq0$）不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1917-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；本弧给孪生族的两级塌缩定理（PROVED）：'
            '对一切 $m\\ge3$，$\\Delta(K_{m,n})=(1+mt)^{2n-2m+4}Q_\\Delta$、$\\Phi(H,g)=(1+mt)^{2n-2m+3}Q_\\Phi$，'
            '机制为 $N_A^{m-1}$ 把全分离压成单块 $D$ 加 $Q(D)=0$、$\\mathrm{polar}_Q(D,c)=-A(c)$；'
            '并把 $(BL)$ 的系数级闭式扩到 $K_{5,n}$、$K_{6,n}$（三 $x$-类全非负），一般 VC-3 的系数级 $(BL)$ 在 $3720$ 次精确求值上零违例（COMPUTATIONALLY_VERIFIED）。'
            '已闭合：VC-3 全族、$K_{3,n}$..$K_{6,n}$ 的 $\\Delta$，$(BL)$ 的 $K_{3,n}$..$K_{6,n}$。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80$ 例，代数门 $392/392$；反例只能落在 $n\\ge7$ 且非顶点覆盖 3。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

old_queue = ('本弧追加动作③：顶点覆盖 $k=4$ 的 $15$ 态转移矩阵（$\\mathrm{Bell}(4)$）与 $k=3$ 族的 $(BL)$ 门'
             '（判据：$k=3$ 闭式已到手，$k=4$ 若同法给出全非负闭式则把“显号恒等式”族扩一层）。')
new_queue = ('本弧已执行动作③（$k=4$ 的 $15$ 态与 $(BL)$ 的 $K_{3,n}/K_{4,n}$ 闭式，R1909-A/R1913-A/R1916-A），并追加动作④：把两级塌缩（R1917-A）当归纳步骨架，'
             '检验“孪生类”能否换成“至多 $c$ 个例外邻域”的定量退化；判据：塌缩只依赖 $N_A^{m-1}$ 压成 $D$ 与 $\\mathrm{polar}_Q(\\cdot,D)=-A(\\cdot)$ 两条，'
             '若例外邻域只贡献 $O(1)$ 层扰动则得 $\\Delta$ 的 $\\lambda$ 指数律的退化版。')

old_review_anchor = '## 12 当前状态、依赖地图与下一步'
REVIEW = r'''**R1917 对抗审查（两级塌缩定理与孪生族 $(BL)$）.**
档次：本弧首个对一般 $m$ 成立的 $\Delta$ 与 $\Phi$ 结构定理（指数律由逐 $m$ 核验升为对一切 $m\ge3$ 证明），二区可发表增量；对象仍是完全孪生族 $K_{m,n}$，离 ER 2-核很远，不改变 P1a 状态。
硬伤：① 塌缩只解释 $\lambda$ 幂，不解释括号 $Q$ 的系数正性（后者仍靠 $m\le6$ 的显式闭式与插值门）；② 一般 VC-$k$ 图无统一 $\lambda$ 因子，定理不外推；③ “指数精确”只对 $m=3..6$ 核验，未给一般 $m$ 的非零性证明；④ $K_{5,n}/K_{6,n}$ 的括号只以脚本复跑为准，正文仅列 $m=5$、$x=v$ 一例；⑤ 一般 VC-3 的系数级 $(BL)$ 是 $3720$ 次求值窗口，不是证明。
升档路径：① 把两级塌缩升为“$s$ 级塌缩”，解释 $Q$ 的低阶系数；② 写出 $i+j=2m-4$ 层的显式恒等式（当前只有经验非零）；③ 用例外邻域的 $O(1)$ 层扰动做非孪生族的定量退化。

'''
INSERT_ANCHOR = '## 6 严格下界机器'


def assemble(text, dl, db, lines, nbytes):
    t = text.replace('@@DL@@', str(dl)).replace('@@DB@@', str(db))
    t = t.replace('@@LINES@@', str(lines)).replace('@@BYTES@@', str(nbytes))
    return t


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    with io.open(DOC, 'r', encoding='utf-8', newline='') as f:
        text = f.read()
    assert '\r' not in text
    old_lines = text.count('\n') + 1
    old_bytes = len(text.encode('utf-8'))
    lines = text.split('\n')
    assert lines[6].startswith('最新 R = R1916-A'), lines[6][:40]
    assert text.count(INSERT_ANCHOR) == 1
    assert text.count(old_queue) == 1, 'queue anchor not unique'
    assert text.count(old_review_anchor) == 1
    # build new text
    body = text.replace(old_queue, new_queue)
    body = body.replace(old_review_anchor, REVIEW + old_review_anchor)
    body = body.replace(INSERT_ANCHOR, R1917 + '\n' + INSERT_ANCHOR)
    # replace frontier line
    old_frontier = lines[6]
    assert body.count(old_frontier) == 1
    body = body.replace(old_frontier, FRONTIER)
    # fixed point for deltas and statistics
    dl, db, nlines, nbytes = 0, 0, 0, 0
    for _ in range(60):
        cand = assemble(body, dl, db, nlines, nbytes)
        nl2 = cand.count('\n') + 1
        nb2 = len(cand.encode('utf-8'))
        if (dl, db, nlines, nbytes) == (nl2 - old_lines, nb2 - old_bytes, nl2, nb2):
            final = cand
            break
        dl, db, nlines, nbytes = nl2 - old_lines, nb2 - old_bytes, nl2, nb2
    else:
        raise RuntimeError('no fixed point')
    for ph in ('@@DL@@','@@DB@@','@@LINES@@','@@BYTES@@'):
        assert ph not in final, ph
    assert final.count('\n') + 1 == nlines
    assert len(final.encode('utf-8')) == nbytes
    assert final.count('|') == text.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))
    print('frontier stats line:', [l for l in final.split('\n') if l.startswith('最新 R = R1917-A')][0][-60:])


if __name__ == '__main__':
    main()
