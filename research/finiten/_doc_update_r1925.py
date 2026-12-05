import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1925.md'

R1925 = r'''**R1925-A（$(BL)$ 在 VC-4 $T$-族上的系数级门；COMPUTATIONALLY_VERIFIED）.**
对 R1924-A 的 $8$ 个 $T$-族，取 $n=2,3$ 的全部边 $g$（至多一个终端端点）与 $n=4$ 的 $T=\varnothing,(u,w),(u,v,w)$ 三族全部此类边，用子集枚举引擎算 $\Phi=\mathrm{polar}_Q(c(H),c(H/g))$ 并逐系数检查：共 $184+53=237$ 个 $(T,n,g)$ 实例，$\Phi$ 的负系数计数 $0$（$n=2$ 为 $2$-连通加边、$n=3,4$ 覆盖 $5$-连通族）。故这 $8$ 个族在 $n\le4$ 窗口的系数级 $(BL)$ 成立；符号闭式（$15$ 态转移 $+$ 收缩）未做，状态 `COMPUTATIONALLY_VERIFIED`。
门与日志：`logs/vc4_T_BL.log`（$184$ 例）、`logs/vc4_T_BL_n4.log`（$53$ 例）。
与旧结论的关系：把 R1913-A 的 $K_{4,n}$ $(BL)$ 门扩到 $8$ 个 $T$-族与 $n=4$，并把 R1924-A 的 $\Delta$ 侧闭式与 $(BL)$ 侧门配对；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1925-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-4 侧 $K_{4,n}$ 的 $8$ 个 $z$-连边 $T$-族：$\\Delta$ 闭式已证（R1924-A），$(BL)$ 系数级门 $237$ 例零违例（R1925-A）。'
            'VC-3 侧：$(BL)$ $23/24$ 型主体区 $+$ 障碍型 $(c,d)$ 切片闭；孪生扩展三系数对一切 VC-3 核非负（R1918-A、R1921-A、R1922-A、R1923-A）。'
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
    assert lines[6].startswith('最新 R = R1924-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1925 + '\n' + INSERT_ANCHOR)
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
