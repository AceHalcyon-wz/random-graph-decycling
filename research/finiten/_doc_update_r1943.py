import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1943.md'

R1943 = r'''**R1943-A（叶剥离定理与“核为 VC-3”全族；PROVED$+$门；文献对照）.**
叶剥离恒等式：设 $x$ 是非终端叶（$\deg x=1$，邻点任意），则 $c(H)=(1{+}t)c(H{-}x)$（叶边永不出圈，逐森林双射），故
$$\Delta(H)=(1{+}t)^2\Delta(H{-}x).$$
门 $200/200$（叶邻为终端与非终端两种，$n\le7$）。
迭代：剥尽非终端叶得核 $\mathrm{core}(H)$，则 $\Delta(H)=(1{+}t)^{2L}\Delta(\mathrm{core}(H))$，$L$ 为剥离次数。
定理：若 $\mathrm{core}(H)$ 的每条边至少一端在 $\{u,v,w\}$（即核为 VC-3），则 $\Delta(H)\succeq_{\rm coeff}0$ 无条件成立——叶因子非负且核由 R1939-A 给出正性，无需额外归纳假设。
门：随机“VC-3 核 $+$ 随机树”图（$n\le8$、$m\le11$）$197/197$ 系数级非负（`research/finiten/leaf_core_class.py`）。
族谱位置：$\Delta\succeq0$ 的已证无限族谱为 树（R1846-A 精确平方）$\subset$ VC-3（R1939-A）$\subset$ 核为 VC-3（本条，可带任意附着树）；三者均与 ER 图远（ER 图的核无小覆盖），故本条不直接推进 P1a，只加宽无条件域。
文献对照（思想迁移）：arXiv:2311.00965《On Negative Correlation of Arboreal Gas on Some Graphs》证明大 $\beta$ 下相邻边负相关、$K_n$ 极端 $\beta$ 下任意两边的负相关（Theorem 2.1/2.2），与本文的全 $t$、系数级、VC-3 全族的结论互补；本次检索未发现 VC-3 全族的先例（检索未穷尽，不作优先权声明）。
主靶不变；$(BL)$ 侧本条不适用（叶剥离只给 $\Delta$ 的乘积律，不给边差结构）。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1943-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 全族已闭环（R1939-A 的 $\\Delta\\succeq_{\\rm coeff}0$ 与 R1940-A 的 $(BL)$ 无条件；两条独立门 $149/149$ 与 $98/98$），并经叶剥离定理（R1943-A：$\\Delta(H)=(1{+}t)^{2L}\\Delta(\\mathrm{core})$）扩到“核为 VC-3”族（$197/197$）。'
            '边界：$15$ 态 LP no-go（R1939-A）$+$ 链式不塌缩（R1941-A）把“非终端邻接”的代数分解判死；增量不等式只剩 VC-4 八 $T$-族与一般情形两处承重。'
            'VC-4 八 $T$-族仍经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1942-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1943 + '\n' + ANCHOR_R)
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
