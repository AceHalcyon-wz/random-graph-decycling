import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1951.md'

R1951 = r'''**R1951-A（混 twin 类锥的朴素标度律判否；no-go）.**
试探（单类律 R1922-A/R1924-A 的直接推广）：设锥上的顶点按邻域型分两类，计数 $a,b$、类权 $\lambda_i=1{+}(\vert T_i\vert{+}1)t$，问是否有
$$\Delta=(?)\ \lambda_1^{2a}\lambda_2^{2b}\,Q(a,b,t),\qquad Q\ \text{对}\ (a,b)\ \text{二次}.$$
判决：取 $(T_1,T_2)=(\{u,v,w\},\{u\})$、$t=2$ 的 $(a,b)\in\{0,1,2\}^2$ 网格，比值 $\Delta/(\lambda_1^{2a}\lambda_2^{2b})$ 依次为 $4,\ 1196/135,\ 2108/135,\ 190600/6561,\ \dots$——非整且仍带 $\lambda_1$ 残余分母，$8$ 个方程无解，故该标度律假。
原因：单类律的指数是 $2n{-}4$（满邻域 $K_{4,n}$，R1910-A/R1924-A）而非 $2n$；混类时每类指数还依赖其余类的结构，须按逐类清分母（R1918-A/R1930-A 的 $K_S$ 机制）记账，不能期望统一的 $\lambda^{2n}$ 因子。
后果：混 twin 类锥的显号闭式须走“逐类 $\lambda$ 指数 $+$ 多项式商”路线；R1950-A 的 $118/118$ 门支持结论但未给显式；$z$-枢纽一般类仍 OPEN，故 VC-4 一般族仍 OPEN。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1951-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 已归约到 $z$-枢纽锥类（R1949-A/R1950-A）；混 twin 类锥的朴素 $\\lambda^{2n}$ 标度律判否（R1951-A，须走逐类清分母）；$z$-枢纽一般类仍 OPEN。'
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
    assert lines[6].startswith('最新 R = R1950-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1951 + '\n' + ANCHOR_R)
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
