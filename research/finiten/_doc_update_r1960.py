import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1960.md'

R1960 = r'''**R1960-A（第二壳的穷举窗与 $K_4$ 极值；电学路线止于第 3 壳；CONJECTURAL 比值门）.**
穷举 $n=5$：全部 $603$ 个连通图、$3660$ 个相邻对（$e,f$ 非桥、$G-e-f$ 连通）上 $[t^{2n-5}]\Delta\ge0$ 零违例，最小值 $3$（有理精确；`research/finiten/second_shell_electrical.py` 的精确核）。$K_4$（终端 $0,1,2$、$e=(0,1)$、$f=(1,2)$）逐项：$\Delta=[0,1,8,19,16]$（五型引擎与删–缩两式 $3/3$ 相等）、$Q(G)=15/16$、$Q(G-e)=Q(G-f)=5/4$、$Q(G-e-f)=2$、$A=64$、$B=48$、$H_0=16$、$\Delta Q=-7/16$、$H_1=19$；比值 $H_0(Q_e+Q_f)/(B\vert\Delta Q\vert)=40/21$ 为目前所见最小值。
大样本（电学快算：$\tau$ 用 Kirchhoff 行列式、$Q$ 用 RSW、$H_0=\tau^2u_e(f)^2$）：$K_4$–$K_{12}$ 全部相邻对、$K_{a,b}$（$a\le5$、$b\le10$）、$C_n$（$n\le20$）、轮图、$n\le22$ 的稠密随机图共 $3298$ 例，$H_1\ge0$ 零违例；比值最小值 $40/21$（仅 $K_4$）、中位数约 $3.2$、最大 $122.7$（$W_8$）。
`CONJECTURAL`（比值门）：对一切相邻非桥对（$G-e-f$ 连通）有
$$\frac{H_0\,[Q(G-e)+Q(G-f)]}{B\,\vert Q(G)+Q(G-e-f)-Q(G-e)-Q(G-f)\vert}\ \ge\ \frac{40}{21},$$
等号仅在 $K_4$；等价地 $H_1\ge\frac{19}{40}H_0[Q(G-e)+Q(G-f)]$。它强于 GAP-93 的第二壳，且常数有精确取等例。
路线边界：电学（$L^+$、有效电阻、RSW）可给出第 $0,1,2$ 壳（$H_0=\tau^2u_e(f)^2$、$H_1$ 见 R1959-A），第 $3$ 壳起需要 $\tau_3$；行列式类恒等式只访问 $\prod_C\vert C\vert$-加权计数（R1753-A），故电学墙由 R1753-B 的第 $2$ 壳上移到第 $3$ 壳。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1959-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1960 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1959-A', '最新 R = R1960-A')
    stats_old = '文档统计：2057 行 / 559869 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '第二壳另有穷举窗（$n=5$ 全部连通图 $3660$ 个相邻对零违例、最小值 $3$）与比值门 $H_0(Q_e+Q_f)/\\vert B\\Delta Q\\vert\\ge40/21$（$K_4$ 取等，R1960-A）；'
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
