import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1955.md'

R1955 = r'''**R1955-A（审计：R1938–R1954 账本与“小不变子空间”no-go）.**
账本：$17$ 块（R1938-A..R1954-A）齐备；文档 $2016$ 行 / $550\,386$ B、管道符 $0$、CR $0$、美元定界符偶；正文引用的 $26$ 个 `research/finiten/*.py` 全部存在；`research/README.md` 索引含 R1938..R1954 全部标签；$\S0.0$ 指 R1954-A。
新 no-go（线性跨度）：对 $z$-枢纽锥类取 $z\in S$ 的 $8$ 个五型外的 $15$ 态矩阵 $M^{(4)}_S$（$S\subseteq\{u,v,w,z\}$、$z\in S$），自 $e^{(4)}=c(K_4)$ 出发，长度 $1$ 乘积的跨度 $\dim=8$（正是 R1938-A 的 $M_S$ 直和五型影子），但长度 $2$ 即达 $\dim=15$（满）。故“锥的乘积落在低位不变子空间”这一路线不成立——$15$ 态全维参与，$z$-枢纽的双线性引理必须在满 $15$ 态（或 R1953-A 的 $22$ 态标记转移）上处理，不能借维数塌缩。
读数（数值 $t=1.7$、数值秩容差 $10^{-9}$；脚本 `research/finiten/cone_span.py`）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1955-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 归约链：R1949-A（$z$-枢纽）$+$ R1953-A（标记锥转移）$+$ R1954-A（删–缩递推）；剩余缺口 $=$ 多重边锥类的双线性引理 $B(M_{T}v,v\')\\succeq0$，且锥乘积的线性跨度无低位塌缩（R1955-A：长 $1$ 为 $8$、长 $2$ 满 $15$）。'
            '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定非归约路线的形态。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$；权威 $\\Delta$ 重核 $600/600$ 与 $2016/2016$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

ANCHOR_R = '## 6 严格下界机器'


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
    assert lines[6].startswith('最新 R = R1954-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1955 + '\n' + ANCHOR_R)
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
    assert final.count('|') == text.count('|') == 0
    assert final.count('$$') % 2 == 0
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'), 'dollars', final.count('$$'))


if __name__ == '__main__':
    main()
