import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1926.md'

R1926 = r'''**R1926-A（VC-4 $T$-族 $(BL)$ 的符号核心：$22/32$ 型非负、$10$ 型显式障碍；no-go）.**
对 R1924-A 的 $8$ 个 $T$-族与 $4$ 个盖点 $x$（$g=(x,b)$），用 $15$ 态转移对 $c(H)$ 与 $c(H/g)$ 同步展开（$g=(x,b)$ 收缩外侧点后 $x$ 新增与其余盖点的边，仍为 $4$-盖结构），得
$$\Phi=(1+4t)^{2n-7}\,\Lambda_T^x(n,t),$$
此处把 $\lambda^{n}$ 与 $\lambda^{n-1}$ 以形式幂计入后统一以 $(1+4t)^6$ 清分母。$32$ 个 $(T,x)$ 型中 $22$ 个的 $\Lambda$ 系数全非负（$x\in\{u,w\}$ 全部 $16$ 型，加 $x=v,z$ 的 $6$ 型），故这些型在 $n\ge4$ 上系数级 $(BL)$ 成立；余 $10$ 型含负系数——$x=v$ 对全部 $8$ 个 $T$、$x=z$ 对 $T=\varnothing,(v)$。
恒等式核验：$T=\varnothing$、$x=v$ 时 $\Phi=(1+4t)^{2n-7}\Lambda$ 在 $n=4,5$ 与引擎逐项相等，而 $\Lambda$ 确有负系数，故这 $10$ 型**不存在**该归一化下的显号正性证明（与 R1918-A 第 $24$ 型同一机制：负系数集中在中位终端 $v$ 与第 $4$ 盖点 $z$ 方向）。R1925-A 的引擎门（$n\le4$、$237$ 例）在 $10$ 个障碍型上仍零违例，故障碍只在“显号证法”，不在不等式本身。
门与日志：`logs/vc4_T_BL_sym.log`（$32$ 型）、`logs/vc4_T_BL_ident.log`（恒等式 $n=4,5$）。
与旧结论的关系：把 R1925-A 的 $(BL)$ 门与 R1924-A 的 $\Delta$ 闭式在 VC-4 层配对，并指出 VC-4 的 $(BL)$ 显号证明在“中位终端/第 4 盖点”方向结构性受阻；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1926-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-4 的 $8$ 个 $T$-族：$\\Delta$ 闭式已证（R1924-A），$(BL)$ 符号核心 $22/32$ 型非负、$x=v$（全部 $T$）与 $x=z$（两族）含显式负系数（no-go），引擎门 $237$ 例仍零违例（R1925-A）。'
            'VC-3 侧：$(BL)$ $23/24$ 型 $+$ 障碍型 $(c,d)$ 切片；孪生扩展三系数对一切 VC-3 核非负（R1918-A、R1921-A、R1922-A、R1923-A）。'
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
    assert lines[6].startswith('最新 R = R1925-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1926 + '\n' + INSERT_ANCHOR)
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
