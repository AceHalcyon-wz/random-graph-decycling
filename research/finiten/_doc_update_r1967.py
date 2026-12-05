import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1967.md'

R1967 = r'''**R1967-A（$K_n$ 族前四壳的精确值；一次"去假设"闭式的证伪；负结果）.**
$(BL)_k$ 在 $K_n$ 上的精确值（$g=(0,n-1)$、终端 $(0,1,2)$、五项形 $\Phi$）：$K_4$ 的 $S_0..S_3=[16,13,3,0]$；$K_5$ $[500,495,204,40]$；$K_6$ $[31104,33264,16272,4593]$。四壳全正，且 $S_0(K_n)=H_0(H)-H_0(H-g)+H_0(H/g)$ 在 $K_n$ 上首次给出整族数值锚。
证伪（负结果）：曾猜测 Hu 引理 4.4 的"去 $u_e(f)=0$ 假设"闭式为 $H_1=\tau^2[-f/2+2u_e(f)^2(Q_G+Q_{ef})]$（$f$ 为 Hu 的势和）。随机 $1842$ 个相邻对上 $1830$ 例失败（$K_5$ 真值 $775$ 对预测 $10075/4$），故该形式不成立——Hu 的残差（R1963 前探针所示）不是 $u^2(Q_G+Q_{ef})$ 型。
门：`research/finiten/h1_closed_probe.py`（精确有理，失败计数 $1830/1842$）。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1966-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1967 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1966-A', '最新 R = R1967-A')
    stats_old = '文档统计：2117 行 / 572829 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$K_n$ 族前四壳精确值（$K_4[16,13,3,0]$、$K_5[500,495,204,40]$、$K_6[31104,33264,16272,4593]$）与一次"去假设"闭式证伪（$1830/1842$ 失败；R1967-A）；'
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
