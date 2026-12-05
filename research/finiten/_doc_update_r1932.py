import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1932.md'

R1932 = r'''**R1932-A（VC-4 的 $\Phi$ 加点单调性与 $T$-族 $(BL)$ 全 $n$ 闭合；COMPUTATIONALLY_VERIFIED 加穷举基）**
$\Phi$ 加点单调性在 VC-4 域同样成立：$224$ 个随机 VC-4 图（覆盖 $\{u,v,w,z\}$、外侧独立、$m\le12$）加一个任意邻域型顶点后 $\Phi(H+v,g)\succeq_{\rm coeff}\Phi(H,g)$ 零例外。与 R1931-A 的 VC-3 域（$550/550$）合并，单调性在两类覆盖结构上均无机检反例。
据此闭合 R1926-A 的 $10$ 个障碍型：R1924-A 的 $8$ 个 $T$-族满足
$$\Phi(H_{T,n},g)\succeq\Phi(H_{T,2},g)\succeq_{\rm coeff}0\quad(n\ge2),$$
其中基例由引擎核验——$n=2$ 在 R1925-A（$184$ 例含全 $8$ 族）、$n=1$ 补充 $44$ 个 $(T,g)$ 实例（零负系数）。故这 $8$ 个族的系数级 $(BL)$ 对**一切** $n\ge1$ 成立；R1926-A 的“$10$ 型显式负系数”只否定显号证法，不否定结论。
门与日志：`logs/phi_mono_vc4.log`（$224/224$）、`logs/vc4_T_BL_n1.log`（$44/44$）。
与旧结论的关系：R1926-A 的障碍型经单调性归约后闭合；$\Phi$ 的加点单调性成为 VC-3/VC-4 两族 $(BL)$ 的共同最后环节（仍未证）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1932-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；$\\Phi$ 加点单调性在 VC-3（$550$）与 VC-4（$224$）两域零反例，配合穷举基使 VC-3 整族与 VC-4 的 $8$ 个 $T$-族（全 $n$）的系数级 $(BL)$ 成立——唯一未证环节是该单调性。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 宽核验证。VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式（R1924-A）。'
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
    assert lines[6].startswith('最新 R = R1931-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1932 + '\n' + INSERT_ANCHOR)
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
