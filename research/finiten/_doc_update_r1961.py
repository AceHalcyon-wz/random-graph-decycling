import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1961.md'

R1961 = r'''**R1961-A（第二壳无终端依赖：不相交分支的退化类由平方和闭合；门 $6/6+5/5$ 与 $K_n$ 族）.**
(a) 恒等式与相邻性无关：$\Delta_{ef}(t)=[Z_{G-e}Z_{G-f}-Z_G Z_{G-e-f}]/t^2$，故 R1959-A 的两式
$$H_0=\tau(G)^2u_e(f)^2,\qquad H_1=A\big[Q(G-e)+Q(G-f)\big]-B\big[Q(G)+Q(G-e-f)\big]$$
对一切不同的非桥边对（相邻或不相交、$G-e-f$ 连通）成立。门：$K_4,K_5,K_6$ 的对边与 $K_{3,3}$ 的三类对，$H_1$ 与 $Q$-式有理精确相等 $6/6$。
(b) 退化 $u_e(f)=0$（$\tilde v_e$ 在 $f$ 两端、$\tilde v_f$ 在 $e$ 两端取零）时，arXiv:2610.00549 的 Lemma 4.7 给
$$H_1=\frac{\tau(G)\tau(G-e-f)}{(1-r_G(e))(1-r_G(f))}\sum_{xy\in E(G)}\big(\tilde v_e(x)\tilde v_f(y)-\tilde v_e(y)\tilde v_f(x)\big)^2\ \ge\ 0 .$$
归一化门：$K_4,K_5,K_6$ 的对边 $H_1=4,100,5184$ 与平方和逐位相等；另 $5$ 个随机退化不相交对 $5/5$（$H_1=100$ 全等）。
(c) 无穷族：$K_n$ 的对边（全 $n\ge3$）有 $L^+=(1/n)(I-J/n)$、$\tilde v_e=(1/n)b_e$、$u_e(f)=0$、$r_G(e)=2/n$、$\sum w^2=4/n^4$，故
$$H_0=0,\qquad H_1=\frac{4\,\tau(K_n)\,\tau(K_n-\{e,f\})}{n^2(n-2)^2};$$
$n=4..8$ 的值 $4,100,5184,470596,67108864$ 全为精确平方（平方根 $2,10,72,686,8192$）。即该族顶壳为零、第二壳是首项且为平方。
(d) 定位：不相交分支（第 4 章，等价于一般 Kahn）的第二壳在退化类（含全部 $K_n$ 对边与等势界面胶合类）闭合；非退化不相交对（如 $K_{3,3}$ 的 $u_e(f)=\pm1/9$）仍归 R1960-A 的比值门。对照：相邻对的退化类只有割点（R1960-A，$0/4709$），故本条的退化类是**不相交分支独有**的非空类。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1960-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1961 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1960-A', '最新 R = R1961-A')
    stats_old = '文档统计：2065 行 / 562010 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '第二壳无终端依赖：不相交分支的退化类（含 $K_n$ 对边，$H_0=0$、$H_1=4\\tau\\tau_d/(n^2(n-2)^2)$ 为平方）由平方和闭合（R1961-A）；'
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
