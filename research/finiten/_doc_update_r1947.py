import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1947.md'

R1947 = r'''**R1947-A（族谱归并：孪生扩展族并入 VC-3；$A_\Phi$ 待办作废；队列改写）.**
归并引理（PROVED，一行）：VC-3 图加一个只邻接 $\{u,v,w\}$ 的新顶点后仍 VC-3（新边全触核）；迭代得“VC-3 核 $+$ 任意多全邻域孪生点”仍为 VC-3。
推论：R1907-A 的 VC-3 闭式族、$K_{3,n}$、R1922-A/R1923-A 的 $\Delta$ 侧孪生扩展与 R1927-A 的 $\Phi$ 侧孪生扩展，全部是 R1939-A/R1940-A/R1944-A 的实例。故“$A_\Phi,B_\Phi,C_\Phi$ 的全核符号化”对 $(BL)$ 目的**作废**（仅保留为独立恒等式问题）；R1922-A 的 $80/80$ 门与 R1927-A 的 $40/40$ 门不再承重。
不涵盖：$K_{m,n}$（$m\ge4$）与 $8$ 个 $T$-族——第 4 盖点 $z$ 使图非 VC-3（R1946-A 的三条 no-go 即针对此）。
门：随机“VC-3 核 $+3$–$6$ 个全邻域孪生点”（$n\le9$、$m\le13$）上 $\Delta\succeq0$ $145/145$、$(BL)$ $145/145$（`research/finiten/vc3_subsumption.py`）。
队列改写（旧队首“证增量不等式”降为 VC-4/一般情形专用）：队首三条为 (i) VC-4 的 $\Delta\succeq0$——三条 no-go 已定位可行形态须含跨投影混合项或新不变量；(ii) $(U)$ 侧 U-1/U-2/U-3 原封未动；(iii) 把 VC-3 闭环（多重图 $+$ 块级 $+$ 叶剥离 $+$ 族谱归并，R1938-A..R1947-A）整理成独立单元。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1947-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧已完全闭环：简单/多重图的 $\\Delta\\succeq_{\\rm coeff}0$ 与 $(BL)$ 无条件（R1939-A/R1940-A/R1944-A），并经叶剥离（R1943-A）、割点乘性（R1945-A）与族谱归并（R1947-A：孪生扩展族全部并入 VC-3，$A_\\Phi$ 待办作废）扩到块级与孪生族。'
            'VC-4 一般族仍 OPEN：三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影分解与四投影$+$三合并投影分解 R1946-A）把可行证明形态限定为“含跨投影混合项或新不变量”。'
            'VC-4 八 $T$-族经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1946-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1947 + '\n' + ANCHOR_R)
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
