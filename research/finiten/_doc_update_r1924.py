import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1924.md'

R1924 = r'''**R1924-A（$K_{4,n}$ 的 $z$-连边 $T$-族：闭式与系数级 $\Delta\succeq0$；PROVED-符号核）.**
设 $H_{T,n}$ 由四部 $\{u,v,w,z\}$ 与 $n$ 个全邻域外侧点组成，另加 $z$ 到 $T\subseteq\{u,v,w\}$ 的边（$T=\varnothing$ 即 R1910-A 的 $K_{4,n}$）。用 $\mathrm{Bell}(4)=15$ 态转移（$N^4=0$）、固定边 $z$–$T$ 作用在初态上，得
$$\Delta(H_{T,n})=(1+4t)^{2n-6}Q_T(n,t),\qquad Q_T\in\mathbb Z[n,t],$$
$Q_T$ 系数全非负：$T=\varnothing,(u),(v),(w),(u,v),(u,w),(v,w),(u,v,w)$ 依次为 $18,23,23,23,23,33,23,33$ 个单项，负系数 $0$。故这 $8$ 个无穷族在 $n\ge3$ 上系数级 $\Delta\succeq0$；$n=1,2$ 由引擎核验。
门：恒等式在 $n=3,4,5$ 乘 $8$ 个 $T$ 与子集枚举引擎逐项相等（$24/24$）；$T=\varnothing$ 与 R1910-A 的 $(1+4t)^{2n-4}$ 闭式一致（多出的 $\lambda^2$ 被吸收进 $Q_T$）。脚本与日志：`logs/vc4_T_sym.log`、`logs/vc4_T_gate.log`、`logs/vc4_T_engine.log`。
与旧结论的关系：把 $K_{4,n}$（$4$-连通核内唯一已知的 VC-4 闭式族）扩成 $8$ 个 $T$-族，并给出 $15$ 态转移在 VC-4 上的首个系数级门；VC-4 一般族（$16$ 类邻域）仍 OPEN。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1924-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-4 侧把 $K_{4,n}$ 扩成 $8$ 个 $z$-连边 $T$-族：$\\Delta(H_{T,n})=(1+4t)^{2n-6}Q_T$，$Q_T$ 系数全非负（门 $24/24$）。'
            'VC-3 侧：系数级 $(BL)$ $23/24$ 型主体区 $+$ 障碍型 $(c,d)$ 切片闭（R1918-A、R1921-A）；孪生扩展三系数对一切 VC-3 核非负（R1922-A、R1923-A）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80$ 例，代数门 $392/392$。'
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
    assert lines[6].startswith('最新 R = R1923-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1924 + '\n' + INSERT_ANCHOR)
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
