import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1923.md'

R1923 = r'''**R1923-A（孪生扩展三系数的全核非负性与核外转移；PROVED-符号核加穷举小核）.**
R1922-A 的 $A,B,C_0$ 对一切 $3$-部覆盖核成立：把 $\lambda_S^{n_S}$ 换成形式符号后在 $M\equiv1$ 处取值、并以 $\prod_S\lambda_S^{3}$ 清分母，得 $A=\prod_S\lambda_S^{2n_S-3}\tilde A$、$B=\prod_S\lambda_S^{2n_S-3}\tilde B$、$C_0=\prod_S\lambda_S^{2n_S-3}\tilde C$，其中 $\tilde A,\tilde B,\tilde C\in\mathbb Z[n_S,t]$ 的系数全非负（$uw$ 缺席时 $22/67/112$ 个单项，存在时 $22/68/139$ 个，负系数 $0/0$）；故一切 $n_S\ge2$ 的核有 $A,B,C_0\succeq0$。余下 $n_S\in\{0,1\}$ 的 $2^7\times2=256$ 个核经引擎逐点精确核验，$A,B,C_0$ 亦全非负。合起来：对**每个** VC-3 核（$uv,vw\notin E$、$uw$ 任意），$A,B,C_0\succeq_{\rm coeff}0$，从而由 R1922-A，$\Delta(C+n\,\text{孪生点})\succeq_{\rm coeff}0$ 对一切 $n\ge0$。
与 R1907-A 的关系：该族的 $\Delta\succeq0$ 已由 R1907-A 的全族闭式覆盖，本条不新增族，只给出一条**独立**的分解式证明（二次律 + 三系数非负），并给出核到扩展的转移原理。
核外转移（COMPUTATIONALLY_VERIFIED）：取含第 4 个盖点 $z$（$\{u,v,w,z\}$ 覆盖、任意盖内/外连边）的 $60$ 个随机核，$A,B,C_0$ 仍全非负 $60/60$，故“核 $\to$ 核 $+$ 孪生类”的转移并不依赖 3-部覆盖结构；对一般核的符号判据仍开。
门与脚本：符号核 `logs/twin_core_sym3.log`（$K=3$ 与 $K=4$ 两档）、小核穷举 `logs/twin_core_small.log`（$256/256$）、核外 `logs/twin_core_nonvc3.log`（$60/60$）、端到端 `logs/twin_core_gate.log`（$24/24$）。
主靶不变；本条的意义在于把 $\Delta\succeq0$ 从“整图闭式”改写为“核 $+$ 三系数”的可迭代判据。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1923-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；孪生扩展三系数对一切 VC-3 核系数非负（符号核 $\\tilde A,\\tilde B,\\tilde C$ 加 $256$ 个小核穷举），故“核 $\\to$ 核 $+$ 孪生类”的转移原理成立，且在含第 $4$ 盖点的 $60$ 个随机核上仍成立（COMPUTATIONALLY_VERIFIED）。'
            'VC-3 系数级 $(BL)$：$23/24$ 型主体区 $+$ 障碍型 $(c,d)$ 切片（R1918-A、R1921-A）；$\\Delta/\\Phi$ 孪生塌缩律 R1919-A/R1920-A。'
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
    assert lines[6].startswith('最新 R = R1922-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1923 + '\n' + INSERT_ANCHOR)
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
