import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1966.md'

R1966 = r'''**R1966-A（$(BL)$ 前四壳的带号门；$(BL)_k$ 谱系）.**

定义 $(BL)_k$：$S_k:=H_k(H)-H_k(H-g)+H_k(H/g)\succeq0$（$H_k$ 为同 R1965-A）。由 R1965-A，$(BL)\iff$ 全体 $(BL)_k$ 成立。
门（五型引擎，五项形 $\Phi$，$g$ 至多一个终端端点、收缩用像三元组）：$n=5..9$、$m\le13$、随机 $2$-连通图与随机终端取法，共 $1727$ 个 $(H,g)$：$S_0,S_1,S_2,S_3$ 全部 $\ge0$、零违例；其中 $83$ 例 $\Phi\equiv0$（$g$ 桥或终端退化），其余 $1644$ 例四壳全部严格为正。
谱系：$(BL)_0$ 已由 R1857-A（Schur 余）证明；$(BL)_1$ 由 R1959-A 是电学显式量的带号和（$H_1(X)=A_X[Q(X-e)+Q(X-f)]-B_X[Q(X)+Q(X-ef)]$）；$(BL)_{k\ge2}$ 需 $\tau_{k+1}$，与 R1960-A 的电学墙同层。故 $(BL)$ 的剩余证明责任可写成"$1$ 条已证 $+$ $1$ 条电学带号不等式 $+$ 第 $\ge2$ 壳"。
局限：门的样本非穷举；$(BL)_1$ 的符号仍无证明（只知其为电学量）。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1965-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1966 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1965-A', '最新 R = R1966-A')
    stats_old = '文档统计：2110 行 / 571712 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$(BL)_k$ 谱系（$(BL)_0$ 已证、$(BL)_1$ 电学显式、前四壳门 $1727$ 例零违例；R1966-A）；'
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
