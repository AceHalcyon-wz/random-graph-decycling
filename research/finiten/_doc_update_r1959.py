import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1959.md'

R1959 = r'''**R1959-A（第二壳的电学表达式与 H1-DOM 子靶；对 R1753-B 的“显式值”半边判否；门 $28/28$ 加 $4484$）.**
归一化：$\Delta_{ef}(G)$ 就是文献的 Rayleigh 差 $R_{ef}=Z_{G/e}Z_{G/f}-Z_G Z_{G/ef}=[Z_{G-e}Z_{G-f}-Z_G Z_{G-e-f}]/t^2$（两式与五型引擎 $\Delta$ 逐位相等 $28/28$；`research/finiten/second_shell_electrical.py`），故系数级 Kahn 即 Kahn 猜想（arXiv:2610.00549 的 Conjecture 1.2）的系数级强化。
电学读数：设 $e,f$ 为相邻非桥边、$G-e-f$ 连通，记 $Q=\tau_2/\tau$、$H_0=[t^{2n-4}]\Delta$、$H_1=[t^{2n-5}]\Delta$、$A=\tau(G-e)\tau(G-f)$、$B=\tau(G)\tau(G-e-f)$，则
$$H_0=A-B=\tau(G)^2u_e(f)^2,\qquad H_1=A\big[Q(G-e)+Q(G-f)\big]-B\big[Q(G)+Q(G-e-f)\big],$$
且每个 $Q$ 由 Richman–Shokrieh–Wu 电学公式精确给出：$Q=(1/4)\sum_{e\in E}r(e)^2+(3/4)\sum_{xy\in E}(r(x,o)-r(y,o))^2$（$r$ 为有效电阻，$o$ 任意固定点）。门：有理精确恒等式 $28/28$；$Q$ 的 RSW 公式在样本中出现的每个图上逐个相等（含 $G,G-e,G-f,G-e-f$ 四类）。
判否（R1753-B 的“显式值”半边）：第二壳的**显式值**是电学可得的（$L^+$ 传递电流给 $H_0$，RSW 给四个 $Q$），故“任何行列式/有效电阻/传递阻抗论证都不能给出 $[t^{2n-5}]\Delta$ 的显式值”不成立；仍开的只有符号。新 no-go：$Q$ 的删边超模性假——$Q(G-e)+Q(G-f)-Q(G)-Q(G-e-f)<0$ 在 $246/249$ 个随机相邻对上成立，故第二壳的符号不能由 $Q$-超模性给出。
新子靶（GAP-93 的精确形态）：由 $H_0\ge0$、$B\ge0$ 与实测 $\Delta Q<0$，$H_1\succeq0$ 等价于
$$H_0\big[Q(G-e)+Q(G-f)\big]\ \ge\ B\big[Q(G)+Q(G-e-f)-Q(G-e)-Q(G-f)\big].$$
在 $2$-连通图的 $4484$ 个相邻对上，比值 $H_0(Q_e+Q_f)/(B\vert\Delta Q\vert)$ 的最小值 $1.9157$、中位数 $3.24$（最大值 $449$）：传递电流不仅吞掉 $Q$-税，且约有整倍余量，故“$H_0$ 项主导”是一个有余量的机制而非紧平衡。
退化面：相邻对在 $2$-连通图中 $u_e(f)=0$ 未出现（$0/4709$，与 arXiv:2610.00549 的 Remark 1.6 一致），故该文 Lemma 4.7 的平方和只覆盖割点退化情形，对本项目的非退化第二壳不给力；其退化面留给不相交对分支。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1958-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1959 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1958-A', '最新 R = R1959-A')
    stats_old = '文档统计：2046 行 / 557327 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '第二壳已知电学精确值 $H_1=A[Q(G-e)+Q(G-f)]-B[Q(G)+Q(G-e-f)]$（$Q=\\tau_2/\\tau$ 由 RSW 电阻公式给出，R1959-A），故 GAP-93 的剩余靶是 $H_0(Q_e+Q_f)\\ge B\\vert\\Delta Q\\vert$（实测余量约 $1.9$–$3.2$ 倍）；'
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
