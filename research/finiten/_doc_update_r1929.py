import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1929.md'

R1929 = r'''**R1929-A（VC-3 例外型的全 $4$-计数族：主体区系数级 $(BL)$ 闭合；PROVED-符号核）.**
设例外型 $H(a,b,c,d)$：终端 $u,v,w$ 加 $a$ 个 $\{u,v\}$-、$b$ 个 $\{v,w\}$-、$c$ 个 $\{u,w\}$-、$d$ 个 $\{u,v,w\}$-型顶点（$uw$ 任意），$g=(v,b_d)$。把四计数平移 $2$ 并以 $\lambda_p^{16}\lambda_q^{8}$ 清分母（$\lambda_p=1+2t$、$\lambda_q=1+3t$），得
$$\Phi(H(a{+}2,b{+}2,c{+}2,d{+}2),g)=\lambda_p^{\,2(a+b+c)-4}\lambda_q^{\,2d-4}\,B(a,b,c,d,t),$$
$B$ 为 $138$（$uw$ 缺席）或 $139$（存在）个单项的整系数多项式，**系数全非负、负系数 $0$**。故对一切 $a,b,c,d\ge2$ 有 $\Phi\succeq_{\rm coeff}0$。
门：恒等式在 $(a,b,c,d)=(2,2,2,2),(2,3,2,2),(3,2,2,3),(2,2,3,2)$ 与直接 $\Phi$ 相等（$4/4$）；平移核与 $K_{3,n}$ 一致（$a=b=c=0$ 时退回 R1908-A）。
与旧结论的关系：R1918-A 记该型为唯一未闭障碍；R1921-A 闭合其 $(c,d)$ 切片；本条闭合其主体区（四计数全 $\ge2$），使 VC-3 的 $(BL)$ 状态变为“$24/24$ 型主体区 $+$ 例外型的 $(c,d)$ 切片”，仅余“某计数 $\le1$ 且不在 $(c,d)$ 切片内”的有限角由扫描覆盖。日志：`logs/vc3_lp_exp_4count.log`（指数律 $2(a+b)+2(c-1)^+$）、`logs/vc3_4count_K.log`、`logs/vc3_4count_ident.log`。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1929-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-3 例外型主体区闭合：四计数 $\\ge2$ 时 $\\Phi=\\lambda_p^{2(a+b+c)-4}\\lambda_q^{2d-4}B$，$B$ 全非负（R1929-A），配合 R1918-A/R1921-A 使 VC-3 的 $(BL)$ 达 $24/24$ 型主体区。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 个宽核验证（R1922-A..R1928-A）。VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式、$(BL)$ 核心 $22/32$ 非负（R1924-A、R1926-A）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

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
    assert lines[6].startswith('最新 R = R1928-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1929 + '\n' + INSERT_ANCHOR)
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
    assert final.count('|') == text.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))


if __name__ == '__main__':
    main()
