import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1968.md'

R1968 = r'''**R1968-A（多重图上的双门：$\Delta$ 系数非负与前四壳；门 $658/0$ 与 $380/0$）.**

随机多重图（$n=4..7$、每条边重数 $1$–$3$、$m\le12$、连通）：
(a) $\Delta\succeq_{\rm coeff}0$：$658$ 个相邻非平行终端对（$uv,vw\in E$，随机终端）零违例；五型双式恒等式零失配（`type_engine.delta_poly` 直接支持平行边）。
(b) $(BL)$ 前四壳：$380$ 个 $(H,g)$（$g$ 至多一个终端端点、收缩用像三元组 R1958-A）上 $S_0..S_3\ge0$ 零违例（五项形 $\Phi$）。
位置：把 R1964-A（$\Delta$ 门，简单图 $n=7,8$）与 R1966-A（壳门，简单图 $n=5..9$）同时扩到多重图；与 R1944-A 的 VC-3 多重图 $(BL)$ $230/230$ 互补——后者限 VC-3 结构、本条不限结构但为随机窗。
局限：随机采样、非穷举；平行对（共享两端点的 $e,f$）上森林不能同时含 $e,f$，$\Delta$ 常退化，故有内容的只有非平行相邻对。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1967-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1968 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1967-A', '最新 R = R1968-A')
    stats_old = '文档统计：2128 行 / 575435 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$\\Delta$ 门与 $(BL)$ 壳门同时扩到多重图（$658/0$、$380/0$；R1968-A）；'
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
