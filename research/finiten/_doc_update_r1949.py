import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1949.md'

R1949 = r'''**R1949-A（终域邻接的向上封闭性与 VC-4 归约到 $z$-枢纽类；PROVED$+$门）.**
定理（向上封闭性）：设 $H$ 为**任意**图（不要求 VC-3）、$g$ 为 $\le1$ 终端端点的边、$v$ 为新顶点且只邻接 $S\subseteq\{u,v,w\}$。若 $\Phi(H,g)\succeq0$，则 $\Phi(H{+}v,g)\succeq\Phi(H,g)\succeq0$。证明同 R1948-A：只用 R1938-A 差式对任意五型向量成立、删除–收缩、以及 $R=\alpha A^2+\beta AE$ 的分量非负；无需 VC-3。门：$H$ 含非终端边（非 VC-3）上恒等式与单调性各 $247/247$（`research/finiten/phi_upward.py`）。
VC-4 归约：设 $G$ 以 $\{u,v,w,z\}$ 为覆盖。非终端 $y$ 若与 $z$ 不相邻，则 $y$ 的邻域 $\subseteq\{u,v,w\}$（否则该边未被覆盖）；故可沿剥离序逐个移除，得 $z$-枢纽核 $G_z$（每个非终端都与 $z$ 相邻），且 $\Phi(G,g)\succeq\Phi(G_z,g)$。故：**$z$-枢纽类的 $(BL)$ $\Rightarrow$ 全 VC-4 类的 $(BL)$**。门：$\Phi(G)\succeq\Phi(G{-}Y_1)$ $48/48$。
结构识别：$z$-枢纽图恰是“在 VC-3 图 $H'$（终端 $+$ $Y$，$y$ 接 $T_y\subseteq\{u,v,w\}$）上取锥”（$z$ 邻接一切）。锥的森林计数带分量尺寸倾斜 $\prod_C(1{+}t\vert C\vert)$（D-227 的倾斜机制），而 $H'$ 的 $\Delta$ 由 R1939-A 非负——下一步用矩阵—森林定理的倾斜表示攻击 $z$-枢纽类。
边界：本归约只移除非终端中“不邻 $z$”者；$z$ 与非终端的边全部保留，故 VC-4 的困难精确集中在 $z$-枢纽类。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1949-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧已完全闭环且双证（R1940-A 单因子边差；R1948-A $\\Phi$ 加点单调性 $+$ R1918-A 窗穷举），多重图版 R1944-A，扩域见 R1943-A/R1945-A/R1947-A。'
            'VC-4 已归约（R1949-A）：终域邻接向上封闭 ⟹ 只需证 $z$-枢纽类（每个非终端都与 $z$ 相邻）的 $(BL)$；该类 $=$ 在 VC-3 图上取锥，森林计数带分量尺寸倾斜 $\\prod_C(1{+}t\\vert C\\vert)$（下一步：矩阵—森林倾斜表示）。'
            '既有三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定了非归约路线的形态。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$；权威 $\\Delta$ 重核 $600/600$ 与 $2016/2016$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

ANCHOR_R = '## 6 严格下界机器'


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
    assert lines[6].startswith('最新 R = R1948-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1949 + '\n' + ANCHOR_R)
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
