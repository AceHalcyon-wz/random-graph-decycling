import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1963.md'

R1963 = r'''**R1963-A（$40/21$ 比值门的大样本硬化与两条单调性 no-go）.**

大样本（电学快算，$H_0>0$ 非退化）：随机图 $n=5..12$ 共 $3000$ 个、完全多部图 $12$ 族、循环/正则型 $15$ 族，合计 $65\,788$ 个相邻对，全部满足比值 $H_0(Q_e+Q_f)/(B\vert\Delta Q\vert)\ge 864/451=1.9157$（最小值在 $n=5$ 的 $K_5$ 去两边型上取到），无一个低于 $40/21$；$40/21$ 仍只由 $K_4$（$n=4$）取到。故 R1960-A 的比值门在 $n\le12$ 的结构族上稳定，且次小值与 $40/21$ 之间有真实间隙（$864/451$ 对 $40/21$）。
两条单调性 no-go：① 比值对**加边不单调**——$300$ 次随机"固定 $(e,f)$ 加一条非边"中升 $68$、降 $122$，最大降幅 $20.916\to13.775$（$n=8$、$m=14\to15$）；② 对**加点大体上升但不全**——$200$ 次随机"加一个邻域 $\le3$ 的新点"中升 $119$、降 $13$、平 $0$。故"用加边/加点单调性把 $40/21$ 门归约到小图"的路线不通，极值分析必须直接在 $\tau,\tau_2$ 数据上做。
读法与边界：本条只硬化 R1960-A 的证据并排除一条归约路线，不证明 $40/21$ 门；门的证明仍是 GAP-93 的核心（见 R1962 审查的升档路径 ①）。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1962-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1963 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1962-A', '最新 R = R1963-A')
    stats_old = '文档统计：2088 行 / 567279 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '比值门大样本硬化（$65\\,788$ 个相邻对，min $864/451$、无低于 $40/21$）并排除"加边/加点单调性归约"（R1963-A）；'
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
