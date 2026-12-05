import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1928.md'

R1928 = r'''**R1928-A（孪生扩展转移原理的宽核检验与猜想；COMPUTATIONALLY_VERIFIED 加 CONJECTURAL）.**
对 $200$ 个随机核（$4\le n_C\le7$、$m\le12$、$u,v,w$ 任意嵌入、$uv,vw\notin E$，含 $4$-覆盖及以上结构），取至多一个终端端点的随机边 $g$，计算 R1922-A/R1927-A 的六个系数泛函：$\Delta$ 侧 $A,B,C_0$ 全非负 $200/200$，$\Phi$ 侧 $A_\Phi,B_\Phi,C_\Phi$ 全非负 $200/200$（零违例）。结合 R1923-A（VC-3 核全证：形式核 $\tilde A,\tilde B,\tilde C$ 加 $256$ 个小核）得
已证：一切 VC-3 核的孪生扩展给出系数级 $\Delta\succeq0$ 与系数级 $(BL)$；
已验证：$n_C\le7$、$m\le12$ 的任意随机核同样成立（含覆盖数 $\ge4$）。
猜想（转移原理，`CONJECTURAL`）：对每个含 $u,v,w$ 的核 $C$（$uv,vw\notin E$），六个系数泛函全非负，故
$$\Delta(C+n\ \text{孪生点})\succeq_{\rm coeff}0,\qquad \Phi(C+n\ \text{孪生点},g)\succeq_{\rm coeff}0\quad(n\ge0)$$
成立；其证明把系数级 Kahn 与 $(BL)$ 覆盖到“任意核 $+$ 任意多全邻域孪生点”的族（顶点覆盖数不限），且可按核迭代（孪生点自身再作核）。
门与脚本：`research/finiten/twin_core_broad.py`，日志 `logs/twin_core_broad.log`（$200/200$，两侧零违例；核规模受 $\mathrm{Bell}$ 引擎的 $2^m$ 约束，$m\le12$）。
与旧结论的关系：把 R1922-A/R1923-A/R1927-A 从 VC-3 核推到宽核检验，并把“核 $\to$ 孪生扩展”确认为独立于覆盖数的转移原理；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1928-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；孪生扩展转移原理：VC-3 核已全证（$\\Delta$ 与 $\\Phi$ 两侧、R1923-A/R1927-A），$200$ 个 $n_C\\le7$、$m\\le12$ 的任意随机核全部通过（两侧零违例），据此立猜想（CONJECTURAL）。'
            'VC-3：$(BL)$ $23/24$ 型 $+$ 障碍型 $(c,d)$ 切片；VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式、$(BL)$ 核心 $22/32$ 非负（R1924-A、R1926-A）。'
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
    assert lines[6].startswith('最新 R = R1927-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1928 + '\n' + INSERT_ANCHOR)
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
