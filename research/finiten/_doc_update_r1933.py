import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1933.md'

R1933 = r'''**R1933-A（$\Phi$–$\Delta$ 三图恒等式与 $\Phi$ 单调性的归约；PROVED-恒等式加门）.**
删除–收缩在五型层成立：$c(H)=c(H-g)+t\,c(H/g)$（$20/20$ 与引擎逐项相等）。由 $Q$ 的二次结构（$\Delta=Q(c)$、$\Phi=B(c,c')$、$B(u,v)=Q(u+v)-Q(u)-Q(v)$）即得
$$\Phi(H,g)=\frac{\Delta(H)-\Delta(H-g)+t^2\Delta(H/g)}{t},$$
门：$60$ 个随机 $(H,g)$ 上与直接 $\Phi$ 逐项相等（$60/60$）。
推论（单调性的归约）：
$$\Phi(H{+}v,g)-\Phi(H,g)=\frac{1}{t}\Big\{[\Delta(H{+}v)-\Delta(H)]-[\Delta(H{-}g{+}v)-\Delta(H{-}g)]+t^2[\Delta(H/g{+}v)-\Delta(H/g)]\Big\},$$
第 $1$、$3$ 项非负由 R1914-A（$\Delta$ 的孪生单调律，已证），故 $\Phi$ 的加点单调性**等价归约**为增量不等式
$$\Delta(H{+}v)-\Delta(H)\ \succeq\ \Delta((H{-}g){+}v)-\Delta(H{-}g),$$
后者 $200/200$ 零反例（$n\le7$、$m\le11$、任意邻域型新顶点）。R1931-A/R1932-A 的整族 $(BL)$ 闭合因此只依赖这一条增量不等式（连同 R1914-A 与穷举基）。
与旧结论的关系：恒等式把 $(BL)$ 的 $\Phi$ 写成三张图的 $\Delta$ 线性组合，从而把 VC-3/VC-4 的 $(BL)$ 全部压到“$\Delta$ 的加点增量在子图上更小”这一条；恒等式本身与 $(BL)$ 等价，不提供新证明杠杆（与 R1906-A 的等价性一致）。日志：`logs/dc_test.log`、`logs/phi_delta_identity2.log`、`logs/delta_increment_mono.log`。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1933-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；恒等式 $\\Phi=[\\Delta(H)-\\Delta(H-g)+t^2\\Delta(H/g)]/t$（门 $60/60$）把 $\\Phi$ 单调性归约为增量不等式 $\\Delta(H{+}v)-\\Delta(H)\\succeq\\Delta((H{-}g){+}v)-\\Delta(H{-}g)$（$200/200$），故 VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 只依赖此一条加 R1914-A 与穷举基。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 宽核验证；VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式（R1924-A）。'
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
    assert lines[6].startswith('最新 R = R1932-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1933 + '\n' + INSERT_ANCHOR)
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
