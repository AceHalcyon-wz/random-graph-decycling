import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1942.md'

R1942 = r'''**R1942-A（审计：R1938–R1941 账本、第二条独立引擎门与队列改写）.**
独立引擎门（新）：绕过传输积，直接用 `type_engine` 对随机 VC-3 图（$n\le7$、$m\le11$、含终端--终端基边）逐边计算 $\Phi=[\Delta(H)-\Delta(H{-}g)+t^2\Delta(H/g)]/t$：$98/98$ 系数级非负（`research/finiten/vc3_bl_engine_gate.py`）。这是 R1940-A 的第二条独立验证路径（第一条是传输积 $149/149$）。
账本：R1938-A 至 R1941-A 四块齐备；本轮前文档 $1910$ 行 / $531\,420$ B，本轮后统计见下方；管道符 $0$、CR $0$、美元定界符计数为偶。
队列改写：VC-3 的 $(BL)$ 已不依赖增量不等式（R1940-A），故增量不等式只剩两处承重——VC-4 八 $T$-族与“$\ge1$ 个非终端邻点”的一般情形。新队首三条：① 把单因子边差法推到“非终端点 $\le2$”类（$15$ 态显式矩阵 $+8$ 个基图的有限多项式检验）；② 一般 $(BL)$ 的“非比例”结构（R1941-A 已排除比例形态，须找替代不变量）；③ 若 ①② 两轮无净增，把 R1939-A/R1940-A 的 VC-3 闭环整理成独立单元（含两条独立门与显号闭式）。
风险登记：星形机制的可证域已到边界（终端核邻接）；继续在“非终端邻接”上做代数分解按 R1939-A 的 LP no-go 与 R1941-A 的链式反例应视为已判死。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1942-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 全族已闭环：$\\Delta\\succeq_{\\rm coeff}0$（R1939-A）与 $(BL)$ 无条件（R1940-A；两条独立验证路径——传输积 $149/149$、直接引擎 $98/98$）。'
            '边界：$15$ 态 LP no-go（R1939-A）$+$ 链式不塌缩（R1941-A：$2$-链仅 $15/64$、叶边律 $211/306$ 失败）把“非终端邻接”的代数分解判死；增量不等式只剩 VC-4 八 $T$-族与一般情形两处承重。'
            '新队首：① “非终端点 $\\le2$”类的单因子边差扩展；② 一般 $(BL)$ 的非比例结构；③ VC-3 闭环的独立成文。'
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
    assert lines[6].startswith('最新 R = R1941-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1942 + '\n' + ANCHOR_R)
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
