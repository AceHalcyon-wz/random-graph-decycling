import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1950.md'

R1950 = r'''**R1950-A（$z$-枢纽的锥结构：混 twin 类分解与根化森林读法；门）.**
结构：$z$-枢纽图恰是 VC-3 图 $H'$（终端 $+$ $Y$，$y$ 接 $T_y\subseteq\{u,v,w\}$）上的锥。其森林计数为
$$c(G)=\sum_{F'\subseteq E(H')} t^{\vert F'\vert}\prod_{C\in\mathrm{comp}(F')}(1{+}t\vert C\vert)\,e_{\tau(F')},$$
倾斜因子的展开把每个分量二分为“未标记”或“标记 $+$ 选根（权 $t\vert C\vert$）”，故 $c(G)$ 是**部分根化森林**计数（被标记分量各带一权 $t$ 的根）；特别地全标记即全根化，归入矩阵—森林定理 $\det(tL{+}xI)$ 的倾斜形态（D-227），部分根化对应其全 minor/求导形态。
门：单类满邻域即 $K_{4,n}$，逐项复现 R1910-A 的 $n\,t^2(1{+}4t)^{2n-4}B_4$（$n=1..4$）；混 twin 类的锥（$T_y$ 取 $7$ 类、$1$–$4$ 个顶点）$\Delta\succeq0$ $118/118$、$(BL)$ $118/118$（`research/finiten/cone_classes.py`）；小例因子分解如 $(a,b)=(1,1)$ 给 $t^2(1{+}t)(2t{+}1)(2t^2{+}2t{+}1)(4t^2{+}3t{+}1)$，系数全非负。
命题（结构，非证明）：$z$-枢纽类的 $\Delta$ 是部分根化森林计数的二次泛函，故经 R1949-A 的归约，VC-4 的 $(BL)$ 可望由“锥的极大秩 $+$ 全 minor 正性”证明；D-304(b) 的一般秩失败提示须用锥特有的极大秩结构（$z$ 邻接一切）。
限定：混类闭式（如 $(1{+}kt)$ 幂次律）未给；本条只登记结构读法与门，不作定理。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1950-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 已归约到 $z$-枢纽类（R1949-A）；该类 $=$ 在 VC-3 图上取锥，$\\Delta$ 是部分根化森林计数的二次泛函（R1950-A），故下一步主攻“锥的矩阵—森林倾斜/全 minor 正性”。混合 twin 类门 $118/118$。'
            '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定非归约路线的形态。'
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
    assert lines[6].startswith('最新 R = R1949-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1950 + '\n' + ANCHOR_R)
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
