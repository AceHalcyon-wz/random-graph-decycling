import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1934.md'

R1934 = r'''**R1934-A（R1917–R1933 弧的账本与对抗审查；审计轮）.**
本弧 $17$ 条 R 块齐备；审计读数：文档 $1804$ 行 / $510\,730$ B、管道符 $0$、VT $0$、CR $0$、美元符偶、R 块末三处索引（正文、$\S0.0$、`research/README.md`）一致。
新证：孪生族的塌缩与扩展律（R1917-A、R1919-A、R1920-A、R1922-A、R1927-A）；VC-3 的 $(BL)$ 全族（R1918-A、R1921-A、R1929-A、R1930-A）；VC-4 八 $T$-族（R1924-A、R1926-A、R1932-A）；$\Phi$–$\Delta$ 三图恒等式（R1933-A）。no-go：VC-4 符号核心 $10/32$ 型含显式负系数（R1926-A）；三事件缺陷非单调（D-311）。
唯一承重缺口：增量不等式 $\Delta(H{+}v)-\Delta(H)\succeq\Delta((H{-}g){+}v)-\Delta(H{-}g)$（R1933-A，$200/200$ 机检）。它成立则 VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 由“归约”升为“定理”。
审查结论（写入 $\S11.6$）：三处硬伤（增量不等式未证；显号恒等式在 $x=v,z$ 方向不存在，只能走归约；孪生结构不可去，非孪生一般图无 $\lambda$ 结构）与三条升档路径。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

REVIEW = r'''**R1934 对抗审查（孪生塌缩、VC-3/VC-4 的 $(BL)$ 与单调性归约）.**
档次：本弧把 $(BL)$ 从具名族推到“VC-3 整族 $+$ VC-4 八 $T$-族（经单调性归约）”的系数级结论，并给出 $\Delta$ 与 $\Phi$ 的孪生扩展二次律与 $\lambda$ 指数律；二区可发表增量，但仍不触及一般图与 P1a。
硬伤：① 增量不等式（R1933-A）未证，是两族闭合的唯一缺口，且它本身是 $\Delta$ 侧的不等式（不比 $(BL)$ 弱）；② 显号恒等式在 $x=v$、$x=z$ 方向不存在（R1926-A 的 $10/32$ 型含负系数），故“系数级”结论只能靠归约而非展开；③ 孪生结构不可去：$\lambda$ 因子来自完全孪生类，非孪生的一般 ER 图没有该结构，故本弧不推进 P1a；④ $K_{m,n}$、$T$-族与孪生扩展律的优先权未做定向检索（查询词：twin vertices forest polynomial factorization；arboreal gas twin class；K_{m,n} forest measure closed form），只能写“本次检索未发现先例”；⑤ 基例穷举（$6144$、$237$、$44$、$256$ 例）量级不大，但均为精确枚举。
升档路径：① 证增量不等式——建议把它化为 $I(c)=\Delta(G{+}v)-\Delta(G)$ 在可达向量上的逐项单调，或直接用 $cM=\lambda c+cN$ 的幂零结构做显式展开；② 把 R1933-A 的恒等式用于 $(H_2)$ 的双图形态（$\Phi$ 只出现在两图配对处）；③ 在 $n=7$ 2-连通稀疏档上测“加点单调”，若成立则 $n\le7$ 的 $\Delta\succeq0$ 可由 $n\le6$ 穷举推出，穷举边界升一档。

'''

OLD_QUEUE = ('本弧已执行动作③（$k=4$ 的 $15$ 态与 $(BL)$ 的 $K_{3,n}/K_{4,n}$ 闭式，R1909-A/R1913-A/R1916-A），并追加动作④：把两级塌缩（R1917-A）当归纳步骨架，'
             '检验“孪生类”能否换成“至多 $c$ 个例外邻域”的定量退化；判据：塌缩只依赖 $N_A^{m-1}$ 压成 $D$ 与 $\\mathrm{polar}_Q(\\cdot,D)=-A(\\cdot)$ 两条，'
             '若例外邻域只贡献 $O(1)$ 层扰动则得 $\\Delta$ 的 $\\lambda$ 指数律的退化版。')
NEW_QUEUE = ('本弧已执行动作③④（$k=4$ 的 $15$ 态、$(BL)$ 的 $K_{3,n}$..$K_{6,n}$ 闭式、孪生扩展二次律与 VC-3/VC-4 的 $(BL)$ 归约，R1909-A..R1933-A）。'
             '队首下一动作：① 证增量不等式 $\\Delta(H{+}v)-\\Delta(H)\\succeq\\Delta((H{-}g){+}v)-\\Delta(H{-}g)$（R1933-A，唯一承重缺口；成立则 VC-3 与 VC-4 八 $T$-族的 $(BL)$ 由归约升为定理）；'
             '② 把 R1933-A 的恒等式用于 $(H_2)$ 的双图形态；③ 在 $n=7$ 2-连通稀疏档上测加点单调，若成立可把 $\\Delta\\succeq0$ 穷举边界从 $n\\le6$ 升到 $n\\le7$。')

FRONTIER = ('最新 R = R1934-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；本弧 $17$ 块账本齐备，唯一承重缺口为增量不等式 $\\Delta(H{+}v)-\\Delta(H)\\succeq\\Delta((H{-}g){+}v)-\\Delta(H{-}g)$（$200/200$ 机检）；它成立则 VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 成定理。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 宽核验证；VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式（R1924-A）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

INSERT_ANCHOR = '## 6 严格下界机器'
REVIEW_ANCHOR = '## 12 当前状态'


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
    assert lines[6].startswith('最新 R = R1933-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    assert text.count(REVIEW_ANCHOR) == 1
    assert text.count(OLD_QUEUE) == 1, 'queue anchor not unique'
    body = text.replace(INSERT_ANCHOR, R1934 + '\n' + INSERT_ANCHOR)
    body = body.replace(REVIEW_ANCHOR, REVIEW + REVIEW_ANCHOR)
    body = body.replace(OLD_QUEUE, NEW_QUEUE)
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
