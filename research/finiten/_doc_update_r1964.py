import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1964.md'

R1964 = r'''**R1964-A（$\Delta$ 系数非负门向上扩到 $n=7$ 较稠密档与 $n=8$ 中稠密档；门 $4366/0$）.**

随机 $2$-连通图，随机相邻终端对 $(u,v,w)$（$uv,vw\in E$），权威引擎 `type_engine.delta_poly`（子集枚举加双式互核）：$n=7$、$m=10$–$12$ 与 $n=8$、$m=12$–$14$ 共 $4366$ 例，$\Delta\succeq_{\rm coeff}0$ 零违例，五型双式恒等式零失配。
位置：把 $\Delta\succeq_{\rm coeff}0$ 的证据窗从"$n\le6$ 全穷举 $514\,278$ 例 $+$ $n=7$ 2-连通 $m\le9$ 全穷举 $3\,447\,780$ 例"向上扩到 $n=7$ 的 $m=10$–$12$ 与 $n=8$ 的 $m=12$–$14$；与 R1899-A 的 $(BL)$ 窗（$n=8,9$）互补——后者测 $\Phi$，本条测 $\Delta$。空腔：$n=8$ 的 $m=12$–$14$ 是此前未覆盖的密度档，仍零违例。
局限：随机采样非穷举；$n\ge7$ 的穷举窗无法覆盖稠密档（$2^m$ 成本），故本条的证据强度低于 R1891–R1895 的穷举，主靶（一般图全 $t$ 的 $\Delta\succeq0$ 与平方和恒等式）不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1963-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1964 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1963-A', '最新 R = R1964-A')
    stats_old = '文档统计：2097 行 / 569048 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$\\Delta\\succeq_{\\rm coeff}0$ 门向上扩（$n=7,m=10$–$12$；$n=8,m=12$–$14$；$4366$ 例零违例，R1964-A）；'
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
