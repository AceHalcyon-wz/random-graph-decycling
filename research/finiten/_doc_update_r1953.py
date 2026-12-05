import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1953.md'

R1953 = r'''**R1953-A（锥的正确逐型转移：辐条标记森林；对 R1952-A 的补正；门 $80/80$）.**
正确形态：把 $z$ 的辐条端点记为“标记”——每个 $F'$-分量至多一个标记（两个标记落在同一分量则经 $z$ 成圈，故转移中“一次合并涉及 $\ge2$ 个标记块”直接判零），标记端点贡献权 $t$（即 $\vert C\vert$ 种辐条位置的展开）；**最终型 $=$ 把所有标记所在块经 $z$ 并成一块后的 join**：
$$c(\mathrm{cone})=\sum_{(F',M)}t^{\vert F'\vert+\vert M\vert}\,e_{\mathrm{join}_z(\tau(F'),M)},$$
$M\subseteq V(H')$ 在每个 $F'$-分量中至多取一元、且不同标记分量经 $z$ 合并。
门：$22$ 态转移（partition $\times$ 标记块集）对引擎逐型相等 $80/80$（$\vert Y\vert\le3$、$T_y$ 任意；`research/finiten/cone_typed_transfer.py`）。
与 R1952-A 的关系：R1950-A 的逐型倾斜式假（R1952-A 勘误），本条给出其正确的逐型替代；总量 $Z$ 的倾斜式是忘记型后的影子。与 R1938-A 勘误 (a) 同一机制，但此处以“标记 + 末端 join”显式记账。
意义：$z$-枢纽类的 $\Delta$ 现为该 $22$ 态转移乘积态的二次泛函；下一步是在此转移上证明 $Q\succeq0$（替代已判死的四投影/合并投影线性分解路线，R1946-A）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1953-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 已归约到 $z$-枢纽锥类（R1949-A）；锥的正确逐型转移 $=$ “辐条标记森林 $+$ 末端 $z$-join”（R1953-A，门 $80/80$，补正 R1950-A/R1952-A）；下一步是在该 $22$ 态转移上证明 $Q\\succeq0$。'
            '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定非归约路线的形态。'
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
    assert lines[6].startswith('最新 R = R1952-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1953 + '\n' + ANCHOR_R)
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
