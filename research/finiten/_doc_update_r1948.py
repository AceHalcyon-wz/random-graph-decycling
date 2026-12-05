import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1948.md'

R1948 = r'''**R1948-A（VC-3 的 $\Phi$ 加点单调性：PROVED；R1931-A 的最后一环补齐）.**
定理：设 $H$ 为 VC-3（多重）图、$g$ 为恰一个终端端点的边、$v$ 为新顶点且只邻接 $S\subseteq\{u,v,w\}$。则 $\Phi(H{+}v,g)\succeq\Phi(H,g)$。
证明：由 R1938-A/R1944-A 的差式 $\Delta(H{+}v)=(1{+}Kt)^2\Delta(H)+R_S(c(H))$，其中 $K=\sum_{s\in S}m_s$、$R_S=0$ 若 $\{u,w\}\not\subseteq S$，否则 $R_S=\alpha(t)A^2+\beta(t)AE$（$\alpha,\beta$ 为非负系数多项式；简单图 $\alpha=t^2(1{+}t)^2$、$\beta=2t^2(2t{+}1)$ 或 $2t^2(3t{+}1)$）。对 $H{-}g$、$H/g$ 写同式，并注意 $(H{+}v)/g=(H/g){+}v$（$v$ 不触及 $g$）。代入 R1933-A 三图恒等式：
$$\Phi(H{+}v,g)=\big((1{+}Kt)^2-1\big)\Phi(H,g)+\frac{R(H)-R(H{-}g)+t^2R(H/g)}{t},$$
右端方括号由 $R$ 的二次性与删除–收缩 $c(H)=c(H{-}g)+t\,c(H/g)$ 等于 $2B_R(c(H{-}g),c(H/g))+2tR(c(H/g))$。四项分别 $\succeq0$：$\Phi\succeq0$（R1940-A）、$(1{+}Kt)^2-1\succeq0$、$B_R\succeq0$（$R=\alpha A^2+\beta AE$ 的极化在分量非负向量上非负）、$R(c(H/g))\succeq0$（计数多项式）。证毕。
推论：R1931-A 登记的“唯一未证环节”在 VC-3 上补齐，并给出 VC-3 的 $(BL)$ 的**第二条独立证明**（R1931-A 的归约 $+$ R1918-A 的 $256$ 向量窗穷举 $+$ 本条单调性），与 R1940-A 的单因子边差路线互为交叉验证。
门：随机 VC-3 图上恒等式与单调性各 $150/150$（`research/finiten/vc3_phi_mono.py`）；多重图版同式（$\alpha,\beta$ 换乘数版系数）。
边界：$v$ 只邻终端核；非终端邻接仍按 R1941-A 判死。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1948-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧已完全闭环且双证：$(BL)$ 有 R1940-A（单因子边差）与 R1948-A（$\\Phi$ 加点单调性 $+$ R1918-A 窗穷举）两条独立证明；多重图版 R1944-A；扩域含叶剥离（R1943-A）、割点乘性（R1945-A）、族谱归并（R1947-A）。R1931-A 的“唯一未证环节”就此补齐。'
            'VC-4 一般族仍 OPEN：三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$三合并投影分解 R1946-A）限定可行形态须含跨投影混合项或新不变量。'
            'VC-4 八 $T$-族经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A no-go）。'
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
    assert lines[6].startswith('最新 R = R1947-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1948 + '\n' + ANCHOR_R)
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
