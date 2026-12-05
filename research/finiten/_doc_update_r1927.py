import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1927.md'

R1927 = r'''**R1927-A（$\Phi$ 侧孪生扩展二次律与核族系数级 $(BL)$；PROVED-律 + 40/40 系数门）.**
设核 $C$ 含 $u,v,w$，$H=C+n$ 孪生点（每个只邻 $u,v,w$），$g$ 为 $C$ 中的边且不与孪生点相交。记 $v_0,w_0$ 为 $C$ 与 $C/g$ 的五型向量，$Z=M-\lambda I$（$\lambda=1+3t$），$v_i=v_0Z^i$、$w_j=w_0Z^j$。则
$$\Phi(H,g)=\lambda^{2n-2}\big(A_\Phi n^2+B_\Phi n+C_\Phi\big),$$
$$A_\Phi=B(v_1,w_1)+\tfrac12\big(B(v_2,w_0)+B(v_0,w_2)\big),\quad B_\Phi=\lambda\big(B(v_1,w_0)+B(v_0,w_1)\big)-\tfrac12\big(B(v_2,w_0)+B(v_0,w_2)\big),\quad C_\Phi=\lambda^2B(v_0,w_0).$$
证明：$c(H)=v_0M^n$、$c(H/g)=w_0M^n$，两层塌缩给 $\Phi=\sum_{i+j\le2}$，展开即上式；$n=0$ 时退回 $\Phi(C,g)=B(v_0,w_0)$。
门：恒等式 $8$ 个随机 VC-3 核乘 $n=1,2,3$ 与子集枚举引擎逐项相等（$24/24$）；$40$ 个随机 VC-3 核上 $A_\Phi,B_\Phi,C_\Phi$ 系数全非负（$40/40$），故“VC-3 核 $+$ $n$ 个全邻域孪生点”（$g$ 不触孪生类）整族的系数级 $(BL)$ 成立。
与旧结论的关系：R1920-A 只给了该族的 $\lambda$ 指数，本条给出二次律与系数非负，把 $(BL)$ 的闭式从 $K_{3,n}$..$K_{6,n}$ 扩到“任意 VC-3 核 $+$ 孪生类”；对照 R1922-A/R1923-A（$\Delta$ 侧同一转移原理）。符号化 $A_\Phi,B_\Phi,C_\Phi$ 对全 VC-3 核的非负性未做（同 R1918-A 的 $\lambda$-底障碍）。日志：`logs/twin_phi_quad.log`、`logs/twin_phi_ident.log`。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1927-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；孪生扩展两侧齐备：$\\Delta$ 侧（R1922-A/R1923-A）与 $\\Phi$ 侧（R1927-A）在“VC-3 核 $+$ $n$ 孪生点”族上都有二次律与系数级结论。'
            'VC-3：$(BL)$ $23/24$ 型 $+$ 障碍型 $(c,d)$ 切片；VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式（R1924-A）、$(BL)$ 核心 $22/32$ 非负（R1926-A）。'
            '机检边界：$\\Delta\\succeq0$ 在 $n\\le6$ 穷举 $514\\,278$ 例、$n=7$ 2-连通 $m\\le9$ 穷举 $3\\,447\\,780$ 例，$(BL)$ $1\\,089+80+237$ 例，代数门 $392/392$。'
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
    assert lines[6].startswith('最新 R = R1926-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1927 + '\n' + INSERT_ANCHOR)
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
