import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1952.md'

R1952 = r'''**R1952-A（R1950-A 勘误：锥的倾斜因子化只对总量 $Z$ 成立；逐型版本假）.**
反例：锥 $z$–$\{u,v,w,y\}$、$y$–$\{u,v\}$（单外侧点）。R1950-A 的逐型倾斜式给出 $A=[1,6,14,14,5]$，引擎为 $A=[1,6,11]$——不等。
正确形态：**总量**满足
$$Z(\mathrm{cone})=\sum_{F'\subseteq E(H')}t^{\vert F'\vert}\prod_{C}(1{+}t\vert C\vert),$$
逐系数成立（$4$ 例 $4/4$，`research/finiten/cone_tilt_z.py`）；逐型版本必须把辐条经 $z$ 的 join 计入：扩展森林的型是 $\mathrm{join}(\tau(F'),T)$ 而非 $\tau(F')$（与 R1938-A 勘误 (a) 同型）。
影响：R1950-A 的“部分根化森林”读法只适用于 $Z$；其 $\Delta\succeq0$ 门（$118/118$）与 $K_{4,n}$ 一致性是直接引擎读数，不受影响；R1949-A 的 VC-4 归约只涉及 $\Phi$ 与“$v$ 只邻终端核”，不涉及锥的逐型因子化，亦不受影响。$z$-枢纽类的逐型闭式仍 OPEN。
方法学：这是“乘法因子不保型”的第二次复现（首次为 R1938-A 勘误 (a)）；凡涉及“新点/锥”的乘法因子，须先与引擎逐型对撞后才可写入。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1952-A（勘误）。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 已归约到 $z$-枢纽锥类（R1949-A）；锥的倾斜因子化只对总量 $Z$ 成立、逐型须计 join（R1952-A 勘误）；混 twin 类的朴素 $\\lambda^{2n}$ 标度律判否（R1951-A）；$z$-枢纽一般类仍 OPEN。'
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
    assert lines[6].startswith('最新 R = R1951-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1952 + '\n' + ANCHOR_R)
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
