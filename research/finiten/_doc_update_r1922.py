import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1922.md'

R1922 = r'''**R1922-A（孪生扩展的二次律与新无穷族；PROVED-律 + 80/80 系数门）.**
设 $C$ 为含终端 $u,v,w$ 的任意图（核），$H=C$ 加 $n$ 个孪生点 $b_1,\dots,b_n$（每个只邻 $u,v,w$）。记 $v_0$ 为 $C$ 的五型向量，$M$ 为 $S=\{u,v,w\}$ 的 $5$ 态转移矩阵，$\lambda=1+3t$，$Z=M-\lambda I$，$v_1=v_0Z$，$v_2=v_1Z$，$Q$ 为 $\Delta$ 的二次型、$B$ 为其极化。则
$$\Delta(H)=\lambda^{2n-2}\big(A n^2+B n+C_0\big),\qquad A=Q(v_1)+\tfrac12B(v_0,v_2),\ B=\lambda B(v_0,v_1)-\tfrac12B(v_0,v_2),\ C_0=\lambda^2Q(v_0).$$
证明：$c(H)=v_0M^n=\sum_j\binom nj\lambda^{n-j}v_j$，$v_1,v_2$ 分别支撑在 $\le2$ 块与单块上，故 $Q(v_2)=Q(D)=0$、$B(v_1,v_2)=-A(\cdot)=0$；展开 $Q(c)$ 只余 $j\le2$ 与 $(0,1),(0,2)$ 项。
门：$12$ 个随机 VC-3 核乘 $n=2,3$ 共 $24$ 例与子集枚举引擎逐项相等（$24/24$）；$C$ 为空核时 $A=t^4$、$B=2t^3+t^2$、$C_0=0$，复现 R1907-A 的 $nt^2\lambda^{2n-2}(nt^2+2t+1)$（$n=1,2,3$ 与引擎相等）。系数门：$80$ 个随机 VC-3 核上 $A,B,C_0$ 系数全非负（$80/80$），故对“VC-3 核 $+$ 任意 $n$ 个全邻域孪生点”这一新无穷族有 $\Delta\succeq_{\rm coeff}0$ 对一切 $n\ge0$（$n=0$ 即核本身，归 R1907-A；$n\ge2$ 由 $\lambda^{2n-2}$ 与三项非负；$n=1$ 为 $A+B+C_0\succeq0$）。
局限：$A,B,C_0$ 对一切 VC-3 核的符号非负性未证——七计数下 $v_0$ 带三个不同底 $\lambda_S$ 的符号幂，`sp.Poly` 无法直接判定（与 R1918-A 同一技术障碍），故该族目前是“律 PROVED $+$ 系数门 COMPUTATIONALLY_VERIFIED”。
与旧结论的关系：把 R1907-A/R1910-A 的 $K_{m,n}$ 从“核为空”扩到“任意 VC-3 核 $+$ 孪生类”，并给出核到扩展的转移原理（只需三项系数非负）；主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1922-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；孪生扩展二次律 $\\Delta(C+n\\text{ twins})=\\lambda^{2n-2}(An^2+Bn+C_0)$ 已证（门 $24/24$），$80/80$ 个 VC-3 核的三项系数全非负 $\\Rightarrow$ “VC-3 核 $+$ 全邻域孪生类”新无穷族系数级 $\\Delta\\succeq0$。'
            'VC-3 系数级 $(BL)$：$23/24$ 型主体区 $+$ 唯一障碍型 $(c,d)$ 切片（R1921-A）；孪生塌缩律 R1919-A/R1920-A。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80$ 例，代数门 $392/392$。'
            '状态：P3 已达成；P1a/P1b/P2 未达成；正则 $d=3,4$ 无条件收敛；$d=5$ 的 $\\theta_{RS}$ 非真值；$d\\ge6$ 开。文档统计：@@LINES@@ 行 / @@BYTES@@ B。')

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
    assert lines[6].startswith('最新 R = R1921-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1922 + '\n' + INSERT_ANCHOR)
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
    assert final.count('|') == text.count('|')
    with io.open(DOC, 'w', encoding='utf-8', newline='\n') as f:
        f.write(final)
    print('lines %d -> %d delta %d' % (old_lines, nlines, nlines - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, nbytes, nbytes - old_bytes))
    print('pipes', final.count('|'))


if __name__ == '__main__':
    main()
