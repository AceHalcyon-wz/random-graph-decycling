import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1936.md'

R1936 = r'''**R1936-A（$B_f$ 正性的相容对性与纯代数路线 no-go；COMPUTATIONALLY_VERIFIED）.**
$B_f(c_0,c')\succeq0$（R1935-A）只在**相容对**上成立：取 $c_0=c(H-g)$、$c'=c(H/g)$ 同源于同一 $(H,g)$ 时 $200/200$ 零违例；但
任意非负向量对 $150$ 例中 $43$ 例 $B_f$ 含负系数；
“互不相关的可达对”（$c_0,c'$ 各来自不同的随机图、各自可达）$150$ 例中 $48$ 例含负系数。
故 $B_f\succeq0$ 不是纯代数不等式，也不是“各自可达”就能推出的量——它依赖 $c_0,c'$ 的删除–收缩相容结构（$c(H)=c_0+tc'$ 的同一来源）。这与 R1914-A（孪生单调律只在可达锥成立、任意 $c\succeq0$ 反例 $77/400$）是同一现象：正性载体是“同源对”而非“非负锥”。
后果：R1933-A/R1935-A 的归约链（增量不等式 $\Longleftarrow$ 相容对 $B_f\succeq0$ $+$ R1914-A）不能再降为代数引理；下一步必须在相容对的删除–收缩结构上做证明。
门与日志：`logs/bf_boundary.log`（$150/43$ 与 $150/48$）、`logs/bf_nonneg.log`（$200/0$）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1936-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；$B_f\\succeq0$ 只在删除–收缩相容对上有 $200/0$，任意非负对 $43/150$、无关可达对 $48/150$ 为负 $\\Rightarrow$ 纯代数路线 no-go，缺口落在“相容对结构”上（与 R1914-A 的可达锥现象同型）。'
            'VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 仍经 R1933-A/R1935-A 归约到该条。'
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
    assert lines[6].startswith('最新 R = R1935-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1936 + '\n' + INSERT_ANCHOR)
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
