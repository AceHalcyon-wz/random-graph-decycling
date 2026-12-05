import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1956.md'

R1956 = r'''**R1956-A（多重边锥类：标记转移的乘数推广与 $\Delta\succeq0$ 门）.**
按 R1954-A(ii) 的需要把锥类加宽：准顶点 $z$ 到终端 $t$ 的重数 $m_t\ge0$、到各 $y$ 的重数 $m_y\ge0$，$y$–$T_y$ 任取重数。R1953-A 的标记转移逐字推广：标记顶点 $v$ 的权由 $t$ 换为 $m_vt$（$m_v$ 条平行辐条任选其一），末端仍按“全部标记块经 $z$ 合并”取 join；标记块合并时 $\ge2$ 标记仍判零。
闭合性：沿准边 $e=z$–$y$ 做删–缩，$G{-}e$ 与 $G/e$ 都仍是多重边锥（$G/e$ 中 $y$ 接任准顶点，重数按 $z$ 的旧边累加），故递推在类内闭合。
门：随机多重边锥（$1$–$3$ 个 $y$、准边重数 $0$–$2$、$y$–终端重数 $1$–$2$、$m\le12$）$\Delta\succeq0$ $148/148$（`research/finiten/multicone_delta.py`）；与 R1949-A 的 $z$-枢纽（全重数 $1$）相容。
位置：R1954-A 的递推现完全落在多重边锥类内；该类 $\Delta\succeq0$ 的剩余缺口即其双线性引理 $B(M_{T}v,v)\succeq0$（R1954-A），亦等价于“沿准边加平行边不改号”。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1956-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 归约链：R1949-A（$z$-枢纽）$\\to$ R1954-A（准边删–缩）$\\to$ R1956-A（多重边锥类闭合，门 $148/148$）；剩余缺口 $=$ 多重边锥的双线性引理 $B(M_Tv,v)\\succeq0$；跨度无低位塌缩（R1955-A）。'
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
    assert lines[6].startswith('最新 R = R1955-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1956 + '\n' + ANCHOR_R)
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
