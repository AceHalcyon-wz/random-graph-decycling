import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1944.md'

R1944 = r'''**R1944-A（VC-3 多重图：乘数版星形引理、$\Delta\succeq_{\rm coeff}0$ 与 $(BL)$；PROVED$+$门）.**
乘数版算子：$x$ 到终端 $s$ 有 $m_s\ge1$ 条平行边时
$$M_S^{(m)}:=\sum_{T\subseteq S}\Big(\prod_{s\in T}m_s t\Big)J_T,\qquad c(G{+}x)=M_S^{(m)}c(G),$$
join 语义与 R1938-A 相同（平行边只能取一条，故权为 $m_st$ 而非 $(1{+}t)^{m_s}$）。
乘数版精确差式（把 $m_s$ 写作 $1{+}s_s$ 后系数全非负；符号验证 $4/4$ 与 $8/8$）：
$$\Delta(G{+}x)=(1{+}Kt)^2\Delta(G)+R,\qquad K=\sum_{s\in S}m_s,$$
$R=0$ 若 $\{u,w\}\not\subseteq S$；若 $\{u,w\}\subseteq S$ 则 $R=A\,m_um_wt^2\big[A(1{+}m_ut)(1{+}m_wt)+2E(1{+}Kt)\big]\succeq0$（$A,E$ 为计数多项式）。
单边删除：设 $g$ 为 $z$ 到终端 $t\in S$ 的一条平行边、$P=c(H{-}z)$，则
$$\Delta(H)-\Delta(H{-}g)=t\big((2K{-}1)t+2\big)\Delta(H{-}z)+R',\qquad R'\succeq0,$$
$8$ 种 $(S,\text{去除终端})$ 组合逐一核验。
定理：VC-3 多重图（每条边至少一端在 $\{u,v,w\}$）上 $\Delta\succeq_{\rm coeff}0$ 且对每条恰一个终端端点的边 $\Phi\succeq_{\rm coeff}0$——R1939-A/R1940-A 的简单图限制解除。
门：随机 VC-3 多重图（$n\le6$、$m\le11$、平行重数 $\le3$、含终端--终端基边）$\Delta\succeq0$ $230/230$、$(BL)$ $230/230$；三顶点重数基例 $a,b,c\le3$ 共 $63/63$（`research/finiten/vc3_multi.py`）。
限定：终端--终端边的 $(BL)$ 仍不在假设内；星形机制的可证域边界不变（R1941-A）。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1944-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 全族已闭环且已扩到多重图：$\\Delta\\succeq_{\\rm coeff}0$ 与 $(BL)$ 无条件（R1939-A/R1940-A；乘数版 R1944-A，门 $230/230$ 各两处）；另有叶剥离扩族“核为 VC-3”（R1943-A）与两条独立验证路径（$149/149$、$98/98$）。'
            '边界：$15$ 态 LP no-go（R1939-A）$+$ 链式不塌缩（R1941-A）把“非终端邻接”的代数分解判死；增量不等式只剩 VC-4 八 $T$-族与一般情形两处承重。'
            'VC-4 八 $T$-族仍经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1943-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1944 + '\n' + ANCHOR_R)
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
