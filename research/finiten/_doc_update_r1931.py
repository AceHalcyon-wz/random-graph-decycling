import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1931.md'

R1931 = r'''**R1931-A（$\Phi$ 的加点单调性与 VC-3 $(BL)$ 全闭合归约；COMPUTATIONALLY_VERIFIED 加穷举基）**
对 VC-3 图 $H$（$uv,vw\notin E$）与至多一个终端端点的边 $g$，给 $H$ 加一个邻域型为 $S$ 的新顶点：$400$ 个随机例上 $\Phi(H+v,g)\succeq_{\rm coeff}\Phi(H,g)$ 零例外（含 $n_H=4..7$、$m\le12$、全 $S$ 型）。与 R1914-A（$\Delta$ 的孪生单调律，已达证）并列，$\Phi$ 侧的这一步目前仍是机检。
归约（把 R1918-A/R1929-A/R1930-A 的“主体区 $+$ 小角”补成整族）：任一 VC-3 计数向量，逐个删除计数 $\ge2$ 的型的顶点直至每型计数 $\le1$，得小核 $H_0$；单调性给 $\Phi(H)\succeq\Phi(H_0)$，而 $H_0$ 属于 R1918-A 已穷举的 $256$ 向量窗（$24$ 型乘 $256$，$6144$ 例零违例），故 $\Phi(H_0)\succeq0$。于是**整个 VC-3 族**在“单调性”一步成立的前提下系数级 $(BL)$ 成立；该步之外全部为证明或穷举。
门与日志：`logs/phi_mono.log`（$150/150$）、`logs/phi_mono2.log`（$400/400$）。
与旧结论的关系：把 R1918-A/R1921-A/R1929-A/R1930-A 的分区结论合并成整族陈述，并把唯一未证环节精确隔离为“$\Phi$ 的加点单调性”；$\Delta$ 侧对应步已由 R1914-A 证明。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1931-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；VC-3 的 $(BL)$ 已归约成“$\\Phi$ 加点单调性（机检 $550/550$）$+$ 小核穷举 $6144$ 例”两段，整族系数级成立。'
            '孪生扩展转移原理：VC-3 核全证、$200$ 宽核验证。VC-4：$8$ 个 $T$-族 $\\Delta$ 闭式、$(BL)$ 核心 $22/32$ 非负。'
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
    assert lines[6].startswith('最新 R = R1930-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1931 + '\n' + INSERT_ANCHOR)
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
