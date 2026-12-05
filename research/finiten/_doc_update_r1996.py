import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1996.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1996-A（$(BL^+)$：符号 $st$ 边族与无标记 2-和延拓的传递性）.**
对图 $H$（终端 $s,t$，标记边 $e,f,g$ 均非 $st$ 边）与符号 $\lambda$，把一条 $st$ 边赋权 $\lambda$（含该边的森林恰为 $S$ 内不连通 $s,t$ 的森林）：
$$Z_{H+\lambda st,S}=Z_{H/S}+\lambda\,(Z_{H/S}-R^{st}_{H/S}),\qquad {\rm Br}_{H+\lambda st}=A+\lambda(2A-B)+\lambda^2(A-B+C),$$
定义 $(BL^+)$：${\rm Br}_{H+\lambda st}\in\mathbb{N}[t,\lambda]$，即 $A$、$2A-B$、$A-B+C$ 三系数逐项非负。$(BL^+)$ 的 $\lambda=0$ 与 $\lambda=t$ 分别就是 $(BL)$ 于 $H$ 与于 $H+st$。
定理（`PROVED`）：设 $G=G_1\cup_{s,t}G_2$、标记边全在 $G_1$，记 $A_1(\lambda)={\rm Br}_{G_1+\lambda st}$、$w=Z_{G_2}-R^{st}_{G_2}$、$r=R^{st}_{G_2}$。则
$$\Phi_{G+\lambda st}=w^2A_1(\lambda)+rw\,A_1'(\lambda)+\tfrac{r^2}{2}A_1''(\lambda).$$
故 $(BL^+)$ 于 $G_1$ $\Longrightarrow$ $(BL^+)$ 于 $G$：右端三个系数是 $A_1$ 及其一、二阶导数，而 $w^2,rw,r^2\in\mathbb{N}[t]$。
门：$\lambda=t$ 的恒等式在随机（无 $st$ 边的）$G_1,G_2$ 上 $120/120$ 逐位精确；$A_1$ 的三系数即 R1995-A 的三条，各 $540/540$。
读法：$(BL^+)$ 是“$(BL)$ 对加一条 $st$ 边、且该边权重取符号”的加强形；它把主靶升级为 $\mathbb{N}[t,\lambda]$-成员性，从而在无标记 2-和延拓下自动传递（导数的非负性免费）。若三标记边同属一个 2-和素块（$3$-连通图或圈；圈已由 R1983-A 证），则沿素块分解逐次剥离无标记块即得 $(BL)$。跨块情形仍需分裂公式的正性（R1992-A 的 $D_1D_2$ 与三项 $B$ 形）。
状态：延拓定理 `PROVED`；$(BL^+)$ 于素块 `CONJECTURAL`；$(BL)$ 由 $(BL^+)$ 的 $\lambda=0$ 推出。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R1996 对抗审查（$(BL^+)$ 与 2-和传递性）.**

档次：把主靶重述为 $(BL^+)$（$\mathbb{N}[t,\lambda]$-成员性），并证明它在无标记 2-和延拓下自动传递——这是 2-和归纳机器的封口引理。配合 R1992-A–R1995-A，$(BL)$ 对 $2$-连通图的证明只剩素块（$3$-连通与圈）与跨块分裂两类子靶。属路线级突破。
硬伤：① $(BL^+)$ 本身只在随机样本上验证，素块（$K_4,K_{3,3}$,Petersen,$W_5$）的 $\lambda$-系数未逐项测；② 传递性只覆盖“标记边全在 $G_1$”的延拓，跨块分裂没有 $\lambda$-版本；③ 归纳需要每个中间图都满足 $(BL^+)$——这不是循环论证，但使素块基例成为不可回避的硬核；④ $w=Z-R$ 的赋权实现超出单变量引擎，所有 $\lambda$-结论靠代数恒等式而非独立引擎；⑤ $\lambda=t$ 门只在 $n\le7$、$120$ 例。
升档路径：① 在 $K_4,K_{3,3}$,Petersen,$W_5$ 上把 $A,2A-B,A-B+C$ 逐项测出（素块基例表）；② 把跨块情形写成 $\lambda$-形（$\Phi_{G+\lambda st}$ 的 $(e;fg)$ 分解），检验 $D_1,D_2$ 的 $\lambda$-系数；③ 用 $(BL^+)$ 递归把任意 $2$-连通图归约到素块，得到“$(BL)\Longleftarrow(BL^+)$ 于素块”。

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
    assert lines[6].startswith('最新 R = R1995-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    assert t.count(ANCHOR12) == 1
    t = t.replace(ANCHOR12, REVIEW + ANCHOR12)
    frontier = old_frontier.replace('最新 R = R1995-A', '最新 R = R1996-A')
    ins_old = '零违例；R1995-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$(BL^+)$：符号 $st$ 边族 ${\\rm Br}_{H+\\lambda st}=A+\\lambda(2A-B)+\\lambda^2(A-B+C)\\in\\mathbb{N}[t,\\lambda]$ 与无标记 2-和延拓的传递性 $\\Phi_{G+\\lambda st}=w^2A_1+rwA_1\'(\\lambda)+\\tfrac{r^2}{2}A_1\'\'(\\lambda)$（$120/120$；R1996-A）；')
    stats_old = '文档统计：2516 行 / 636467 B。'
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
    print('counts R1996-A', t.count('R1996-A'))

if __name__ == '__main__':
    main()
