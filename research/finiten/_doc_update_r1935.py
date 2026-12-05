import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1935.md'

R1935 = r'''**R1935-A（增量不等式的双线性分解：缺口缩到 $B_f\succeq0$；PROVED-恒等式加门）.**
固定新顶点邻域型 $S$，令 $f_S(c):=Q(cM_S)-Q(c)$（$\Delta$ 的加点增量作为五型向量的函数）。$f_S$ 是**齐次二次型**，故对任意向量 $c_0,c'$ 有极化展开
$$f_S(c_0+t c')=f_S(c_0)+2t\,B_f(c_0,c')+t^2f_S(c'),\qquad B_f(u,v):=\tfrac12\big(f_S(u+v)-f_S(u)-f_S(v)\big).$$
取 $c_0=c(H-g)$、$c'=c(H/g)$（删除–收缩 $c(H)=c_0+tc'$，R1933-A 已验证），增量不等式 $f_S(c(H))\succeq f_S(c(H-g))$ 等价于
$$2t\,B_f(c_0,c')+t^2f_S(c')\ \succeq\ 0 .$$
第二项非负由 R1914-A（$f_S(c')\succeq0$ 对一切可达 $c'$，已证）；故**只需** $B_f(c_0,c')\succeq_{\rm coeff}0$。
门：$B_f(c_0,c')\succeq0$ 在 $200$ 个随机 $(H,g,S)$ 上零违例（`logs/bf_nonneg.log`）；增量不等式本身在 $300$ 个**一般**随机图（不要求顶点覆盖、$n\le7$、$m\le11$）上零违例（`logs/inc_mono_general.log`），即该现象不依赖 VC-3/VC-4 结构。
与旧结论的关系：R1933-A 的唯一承重缺口进一步缩为“双线性型 $B_f$ 在可达对上的正性”——一个与 $\Delta$ 的 Hessian 有关的陈述；若它成立，VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 即成定理。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1935-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；增量不等式经齐次二次型极化分解为 $2tB_f(c_0,c\')+t^2f_S(c\')\\succeq0$，其第二项由 R1914-A 已证，缺口缩为 $B_f\\succeq0$（$200/200$ 机检；增量不等式在 $300$ 个一般随机图上零违例）。'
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
    assert lines[6].startswith('最新 R = R1934-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1935 + '\n' + INSERT_ANCHOR)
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
