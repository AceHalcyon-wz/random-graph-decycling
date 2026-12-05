import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1945.md'

R1945 = r'''**R1945-A（$(BL)$ 的“含 $g$ 的块为 VC-3”类：割点乘性的直接推论；PROVED$+$门）.**
陈述：设 $g$ 为恰一个终端端点的边。按 R1879-A 的割点分解（$H=H_1\cup H_2$、只共享非终端割点、$g\subseteq H_1$、$H_2$ 只在割点接入）有
$$\Phi(H,g)=\Phi(H_1,g)\,Z(H_2)^2 .$$
$Z(H_2)$ 是森林计数多项式（系数非负），故 $\Phi(H_1,g)\succeq0\Rightarrow\Phi(H,g)\succeq0$。反复分解到 $g$ 所在的 $2$-连通块 $B(g)$，得：若 $B(g)$ 是 VC-3（多重）图，则 $\Phi(H,g)\succeq_{\rm coeff}0$（每块由 R1940-A/R1944-A 供给）。
推论：$(BL)$ 的可证类由“全局 VC-3”扩为“$B(g)$ 为 VC-3”；块树上的其余块（树、VC-3 块等）只贡献 $Z^2$ 因子，不再受限。
门：随机“VC-3 核 $+$ 在非终端割点处挂长度为 $1$–$2$ 的链”（$n\le9$、$m\le11$）在核边上的 $(BL)$ $300/300$（`research/finiten/vc3_block_tree.py`）；作为对照，另跑的 $224/224$（含终端挂点、超出 R1879-A 假设）不并入证明链。
限度和风险：本条只是把已有乘性与 R1940-A/R1944-A 拼接，不产生新的机制；ER 图无固定小覆盖，故对 P1a 主链无直接推进。若 $B(g)$ 非 VC-3（如含 $K_4$ 块或 4-覆盖块），本条不适用——这正是 VC-4 一般族与一般 $(BL)$ 的缺口所在。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1945-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 一侧已成块级闭包：全局 VC-3（简单/多重图）的 $\\Delta\\succeq_{\\rm coeff}0$ 与 $(BL)$ 无条件（R1939-A/R1940-A/R1944-A；门 $149/149$、$98/98$、$230/230$），经叶剥离扩到“核为 VC-3”（R1943-A），经割点乘性扩到“含 $g$ 的块为 VC-3”（R1945-A，门 $300/300$）。'
            '边界：$15$ 态 LP no-go（R1939-A）$+$ 链式不塌缩（R1941-A）把“非终端邻接”的代数分解判死；增量不等式只剩 VC-4 八 $T$-族与一般情形两处承重；$B(g)$ 含 $K_4$/4-覆盖时本条失效。'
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
    assert lines[6].startswith('最新 R = R1944-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1945 + '\n' + ANCHOR_R)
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
