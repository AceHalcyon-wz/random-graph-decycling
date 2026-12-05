import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1930.md'

R1930 = r'''**R1930-A（例外型全计数闭合与逐型清分母原理；PROVED）.**
原理：形式核 $c\mapsto\Phi$ 中每个邻域型 $S$ 的 $\lambda_S$-分母阶不超过 $4$（两个五型向量各贡献至多 $J_S^2$），且 $n_S=1$ 时 $\binom{n_S}2=0$ 使分母阶至多 $2$、$n_S=0$ 时为 $0$。故取 $K_S=4\cdot[n_S\ge2]+2\cdot[n_S=1]$ 有
$$\Phi=\prod_S\lambda_S^{\,2n_S-K_S}\,B,\qquad B\in\mathbb Z[n_S,t],\qquad 2n_S-K_S\ge0\ \text{对一切}\ n_S\ge0,$$
这把 R1918-A 未覆盖的“混合角”（部分计数 $\ge2$、部分 $\le1$）一并覆盖。
对例外型（$x=v$、$S=\{u,v,w\}$、$uw$ 任意）按 $a,b,c\in\{0,1,\ge2\}$（$\ge2$ 记为 $s+2$）、$d\in\{1,\ge2\}$、$uw$ 两态共 $96$ 个模式逐一计算：$B$ 的负系数恒为 $0$（$96/96$，单项数 $11$–$91$）。结合 R1921-A 的 $(c,d)$ 切片，例外型在**一切**计数向量上 $\Phi\succeq_{\rm coeff}0$——其 $(BL)$ 完全闭合。
与旧结论的关系：R1918-A 的“$23/24$ 型主体区、第 $24$ 型未闭”升级为“$24/24$ 型主体区且第 $24$ 型全计数闭合”；其余 $23$ 型的混合角由同一 $K_S$ 原理可扫（每型约 $2058$ 个模式，未跑）。脚本 `research/finiten/vc3_4count_corner.py`、日志 `logs/vc3_4count_corner.log`；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1930-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-3 的 $(BL)$：$24/24$ 型主体区已证，且第 $24$ 型（例外型）全计数闭合（$96/96$ 模式核全非负），仅余 $23$ 型的“混合角”待扫。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 宽核验证（R1922-A..R1928-A）。VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式、$(BL)$ 核心 $22/32$ 非负。'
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
    assert lines[6].startswith('最新 R = R1929-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1930 + '\n' + INSERT_ANCHOR)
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
