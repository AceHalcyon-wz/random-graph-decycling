import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1938.md'

R1938 = r'''**R1938-A（终域星形加点引理：$M_S$ 算子、精确差式与归纳闭合集；PROVED$+$门）.**
固定终端 $u,v,w$，$x$ 为新顶点且只邻接 $S\subseteq\{u,v,w\}$。对 $T\subseteq S$ 定义五型转移 $J_T$：若 $T$ 在型 $\tau$ 的每个块中至多取一元，则 $(J_T)_{\mathrm{join}(\tau,T),\tau}=1$，否则 $0$；其中 $\mathrm{join}(\tau,T)$ 为把 $T$ 各元所在块经 $x$ 并成一块所得分区。则
$$c(G{+}x)=M_S(t)\,c(G),\qquad M_S(t):=\sum_{T\subseteq S}t^{\vert T\vert}J_T .$$
门 $50/50$（五型逐系数；`research/finiten/mono_check.py` 的 Part A 直连 `type_engine.delta_poly`）。实例：$J_{\{u\}}=J_{\{v\}}=J_{\{w\}}=I$；$M_{\{u,v\}}=(1{+}2t)I+t^2J_{uv}$，$J_{uv}$ 把 $A\mapsto B$、$B'\mapsto D$、$E\mapsto D$、$B,D$ 不动。
精确差式（对一切图的 $c(G)$ 成立；符号推导加引擎 $150/150$），记 $Q=\Delta(G)$、$A,E$ 为 $G$ 的五型计数：
- $S=\varnothing$：$\Delta(G{+}x)=\Delta(G)$；
- $\vert S\vert=1$：$\Delta(G{+}x)-\Delta(G)=t(t{+}2)\Delta(G)$，即 $\Delta(G{+}x)=(1{+}t)^2\Delta(G)$；
- $S\in\{\{u,v\},\{v,w\}\}$：$\Delta(G{+}x)=(1{+}2t)^2\Delta(G)$；
- $S=\{u,w\}$：$\Delta(G{+}x)-\Delta(G)=4t(1{+}t)\Delta(G)+A^2t^2(1{+}t)^2+2AE\,t^2(2t{+}1)$；
- $S=\{u,v,w\}$：$\Delta(G{+}x)-\Delta(G)=3t(3t{+}2)\Delta(G)+A^2t^2(1{+}t)^2+2AE\,t^2(3t{+}1)$。
全部右端为“非负系数乘 $\Delta(G)$ 加显式非负项”（$A,E$ 是计数多项式，系数非负），故 $\Delta(G)\succeq0\Rightarrow\Delta(G{+}x)\succeq\Delta(G)$。
推论（归纳闭合集）：R1937-A 的加点单调性在“新点只邻接终端核”时由归纳假设无条件成立；$S$ 落在相关团 $\{u,v\}$ 或 $\{v,w\}$ 内时 $\Delta$ 精确按 $(1{+}\vert S\vert t)^2$ 缩放（团锥缩放律）。Kahn 归纳的剩余缺口由此精确化为“被删顶点的邻域含至少一个非终端点”。
一刻度扩展（一个非终端邻点）：$x$ 只邻接 $S\subseteq\{u,v,w,y\}$（$y$ 非终端）时同法得 $15$ 态算子 $M_S^{(4)}$ 与投影 $\pi$：$c(G{+}x)=\pi M_S^{(4)}v_{15}(G)$，$v_{15}$ 为 $\{u,v,w,y\}$ 的 $15$ 分区森林向量；门 $30/30$。但候选“$\Delta(G{+}x)=(1{+}\vert S\vert t)^2\Delta(G)+R$ 且 $R$ 在 $15$ 符号非负锥上系数非负”为假：每个情形 $R$ 在 $t^2,t^3,t^4$ 各有 $3$ 个负槽，形如 $-v_a v_b$（含与“四点全连通”态之积）。故该情形不能走纯代数，正性必须用可达锥结构（与 R1936-A 同型）。
勘误（本轮自查，D-196 级）：① 逐型分量因子化 $c_\tau(G{+}x)=\sum_{F:\tau(F)=\tau}t^{\vert F\vert}\prod_C(1{+}t\vert S\cap C\vert)$ 为假，乘积因子不保型（$x$ 传导终端连通），只有总量 $Z$ 满足该式；正确形态是算子 $M_S$。② 本地重推 $\Delta$ 时写成 $(A{+}B'{+}E)(A{+}B{+}E)-A(D{-}E)$ 得到非 $\Delta$ 的多项式（正确被减项为 $A Z$，$Z=A{+}B{+}B'{+}E{+}D$；$Q=(B{+}E)(B'{+}E)-A(D{-}E)$ 与之一致），会伪造违例读数；本轮全部读数已改为直接调用 `type_engine.delta_poly`。
门与状态：权威 $\Delta$ 下重核随机 $600/600$、路径与圈的全终端邻域 $2016/2016$ 零违例，R1937-A 的 $n\le8$ 结论保持。主靶不变；$(V)$ 的缺口从“任意邻域”缩到“$\ge1$ 个非终端邻点”。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1938 对抗审查（终域星形加点引理）.**
档次：把 R1937-A 的“同强替换靶”切出第一块可证区（新点只邻接终端核），给出精确差式与团锥缩放律；这是 $(BL)$ 侧首个“无条件归纳步”类结论，但只覆盖被删顶点非终端度为零的情形，不触及 Kahn 归纳的核心（最小度 $\ge3$ 图无此顶点）。
硬伤：① “非终端邻点”情形只有算子引理与负槽诊断，没有正性定理；② 团锥缩放律的“团”只是三点核内的相关团，不能外推到一般相关团；③ 15 态负槽的 $v_a v_b$ 结构未与可达锥的计数单调（分区格上的粗化单调）对接；④ 精确差式依赖 $x$ 为新点，不能用于任意加点。
升档路径：① 用分区格粗化单调 $v_{\tau}\ge v_{\tau'}$（$\tau'$ 更粗）消掉 15 态的三个负槽；② 把两个差式迭代成“逐点剥离”算法，量化每次剥点的 $(1{+}kt)^2$ 增益，冲抵 $(BL)$ 的三图项；③ 最小度 $\ge3$ 情形改走边删除–收缩（回到增量不等式）。
'''

FRONTIER = ('最新 R = R1938-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；'
            '同强替换靶“顶点加点单调性”取得第一块无条件区：终域星形加点引理（R1938-A，PROVED）——新点只邻接终端核 $S\\subseteq\\{u,v,w\\}$ 时 $\\Delta(G{+}x)-\\Delta(G)=t\\alpha_S(t)\\Delta(G)+$ 显式非负项，$S\\subseteq\\{u,v\\}$ 或 $\\{v,w\\}$ 时精确为 $(1{+}\\vert S\\vert t)^2\\Delta(G)$，故归纳步在该情形闭合；剩余缺口精确化为“邻域含非终端点”（$15$ 态算子引理成立，纯代数正性含负槽）。'
            'VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1937-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    assert text.count(ANCHOR_12) == 1
    body = text.replace(ANCHOR_R, R1938 + '\n' + ANCHOR_R)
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
