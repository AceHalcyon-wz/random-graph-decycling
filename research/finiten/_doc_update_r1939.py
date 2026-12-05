import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1939.md'

R1939 = r'''**R1939-A（VC-3 全族的无条件 $\Delta\succeq0$：星形引理的逐点剥离归纳；PROVED$+$门；$15$ 态路线的 LP no-go）.**
定理：设 $H$ 为简单图，$\{u,v,w\}$ 是顶点覆盖（每条边至少一端在核内）。则 $\Delta(H)\succeq_{\rm coeff}0$；由 R1828-A 即 $\mathrm{Cov}(e,f)\le0$ 在 VC-3 子类上无条件成立。
证明（逐点剥离）：设当前图 $G_k$ 有 $k$ 个非终端点，任取非终端 $x$，则 $N(x)\subseteq\{u,v,w\}$，由 R1938-A 的精确差式
$$\Delta(G_k{+}x)=(1{+}\vert S\vert t)^2\Delta(G_k)+R_S(G_k),$$
其中 $R_{\{u,w\}}=A^2t^2(1{+}t)^2+2AE\,t^2(2t{+}1)$、$R_{\{u,v,w\}}=A^2t^2(1{+}t)^2+2AE\,t^2(3t{+}1)$、其余 $R_S=0$；$A,E$ 是计数多项式（系数非负），故 $R_S\succeq0$。于是 $\Delta(G_k)\succeq0\Rightarrow\Delta(G_{k+1})\succeq0$。
基例 $k=0$（三顶点八种边集）逐项核验：$\Delta\in\{0,\,t^2,\,t{+}t^2,\,t{+}2t^2\}\succeq0$。
显号闭式：任取剥离序 $x_1,\dots,x_k$ 得
$$\Delta(H)=\sum_{j=1}^{k}\Big(\prod_{i>j}(1{+}\vert S_i\vert t)^2\Big)R_{S_j}(G_{j-1})+\Big(\prod_{i=1}^{k}(1{+}\vert S_i\vert t)^2\Big)\Delta(G_0),$$
右端每项系数非负——VC-3 类的显号非负展开（R1898-A 的“平方和形态”在本类的替代形态；不同剥离序给不同分解，非负性不依赖序）。
门：传输积 $c(H)=\prod_z M_{S_z}e_A$ 与引擎逐型逐系数一致 $19/19$；$300$ 个随机计数向量（$7$ 个邻域型、各计数 $\le3$、点数至 $21$）上 $\Delta\succeq_{\rm coeff}0$ $300/300$（`research/finiten/vc3_delta_proof.py`）。
$15$ 态路线的 LP no-go：设 $x$ 有一个非终端邻点 $y$、$S\subseteq\{u,v,w,y\}$ 非平凡。线性规划（变量为 $\alpha(t)$ 的系数，约束为 $D_S-\alpha(t)Q_5$ 在 $15$ 个状态符号非负锥上系数非负）对全部 $7$ 个非平凡 $S$ 均不可行；唯一可行是 $S=\{y\}$ 的悬挂点情形 $\alpha=2t{+}t^2$。故“比例于 $\Delta(G)$ 的项加非负余项”这一代数归纳在“$\ge1$ 个非终端邻点”处彻底失效，该情形只能依赖可达锥（与 R1936-A 同型）。
归属与限定：VC-3 的 $\Delta\succeq0$ 不依赖增量不等式，是 Kahn $k=2$ 在 VC-3 子类上的无条件结论；但它严格弱于 VC-3 的 $(BL)$ 归约（R1931-A/R1933-A，后者仍依赖增量不等式）。平行边的重数因子未纳入（本条的 $M_S$ 按简单边定义）。优先权未做定向检索。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1939 对抗审查（VC-3 无条件 $\Delta\succeq0$）.**
档次：首个覆盖无限族的无条件系数级 Kahn $k=2$ 子结论（VC-3），机制（星形算子 $+$ 精确差式 $+$ 逐点剥离）可平移到别的可剥离类；但只是 $\Delta\succeq0$，不是 $(BL)$。
硬伤：① VC-3 类不触及 ER 主问题（ER 图无固定三点覆盖）；② 结论比 $(BL)$ 弱一档，不能替代增量不等式；③ LP no-go 只否定“$\alpha Q_5+$非负”这一分解形态，不排除其他显号分解；④ 显号闭式依赖剥离序（非负性与序无关，但表达式与序有关）。
升档路径：① 与割点乘性（R1878-A）、孪生塌缩（R1919-A）合成“覆盖数 $\le3$ 归约核”的完整类；② 非终端邻接改用可达锥的格不等式替代已失效的代数分解；③ 把 $R_S$ 的二次结构用作 $(BL)$ 三图恒等式的余项估计。
'''

FRONTIER = ('最新 R = R1939-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            '本轮两条净增：终域星形加点引理（R1938-A，PROVED：新点只邻接终端核时 $\\Delta$ 有精确差式，$S\\subseteq\\{u,v\\}$ 或 $\\{v,w\\}$ 时精确按 $(1{+}\\vert S\\vert t)^2$ 缩放）；'
            'VC-3 全族的无条件 $\\Delta\\succeq_{\\rm coeff}0$（R1939-A，PROVED：逐点剥离归纳$+$显号非负闭式$+$传输积门 $19/19$ 与随机计数 $300/300$），并把“一个非终端邻点”的情形经 LP 判为纯代数 no-go。'
            'VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 仍经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$；权威 $\\Delta$ 重核 $600/600$ 与 $2016/2016$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

ANCHOR_R = '## 6 严格下界机器'
ANCHOR_12 = '## 12 当前状态、依赖地图与下一步'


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
    assert lines[6].startswith('最新 R = R1938-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    assert text.count(ANCHOR_12) == 1
    body = text.replace(ANCHOR_R, R1939 + '\n' + ANCHOR_R)
    body = body.replace(ANCHOR_12, REVIEW + '\n' + ANCHOR_12)
    assert body.count(old_frontier) == 1
    body = body.replace(old_frontier, FRONTIER)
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
    for ph in ('@@DL@@', '@@DB@@', '@@LINES@@', '@@BYTES@@'):
        assert ph not in final, ph
    assert final.count('\n') + 1 == nlines
    assert len(final.encode('utf-8')) == nbytes
    assert final.count('|') == text.count('|') == 0
    assert final.count('$$') % 2 == 0
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'), 'dollars', final.count('$$'))


if __name__ == '__main__':
    main()
