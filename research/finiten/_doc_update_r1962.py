import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1962.md'

R1962 = r'''**R1962-A（$Q$ 的删边符号二分：相邻对全次模、不相交对分成两类；不相交分支第二壳门 $390/390$）.**
$n=5$ 穷举：全部 $3660$ 个相邻对上 $\Delta Q=Q(G-e)+Q(G-f)-Q(G)-Q(G-e-f)<0$，即 $Q=\tau_2/\tau$ 在相邻对上严格次模；这解释了 R1960-A 的比值门为何无需分情形。
不相交对则两类都出现。随机 $n=5..8$、$m\le11$、$e,f$ 非桥、$G-e-f$ 连通的 $390$ 个不相交对上：$\Delta\succeq_{\rm coeff}0$ 零违例、$H_1\ge0$ 零违例、$H_1=A[Q_e+Q_f]-B[Q_G+Q_{ef}]$ 逐位 $390/390$；其中 $\Delta Q\ge0$（超模）常见，此时 $H_1=H_0(Q_e+Q_f)+B\Delta Q>H_0(Q_e+Q_f)$ 自动成立。$297$ 个非退化对中比值 $H_0(Q_e+Q_f)/(B\vert\Delta Q\vert)$ 的最小值 $0.0768$ 全部落在 $\Delta Q>0$ 侧，故比值门只在 $\Delta Q<0$ 时才有内容。
推论：R1960-A 的 $40/21$ 比值门是**相邻分支**的陈述；不相交分支拆成“超模类（自动成立）$+$ 次模类（同一门）”，而退化类（$u_e(f)=0$，含 $K_n$ 对边）已由 R1961-A 的平方和闭合。Kahn 猜想的两分支因此有同一第二壳机制，只是符号分工不同。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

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
    assert lines[6].startswith('最新 R = R1961-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1962 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1961-A', '最新 R = R1962-A')
    stats_old = '文档统计：2077 行 / 563890 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$Q$ 的删边符号二分：相邻对全次模（$3660/3660$）、不相交对分超模（自动）与次模（同门）两类，不相交第二壳门 $390/390$（R1962-A）；'
    anchor2 = '三条 no-go'
    assert frontier.count(anchor2) == 1
    frontier = frontier.replace(anchor2, ins + anchor2)
    body = body.replace(old_frontier, frontier)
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
    assert final.count('$$') % 2 == 0
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))


if __name__ == '__main__':
    main()
