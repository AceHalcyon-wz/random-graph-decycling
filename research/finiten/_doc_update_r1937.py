import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1937.md'

R1937 = r'''**R1937-A（顶点加点单调性的二择一：要么 Kahn $k=2$，要么 $n\ge9$ 反例；门 $1400+$）.**
在一般图（不要求顶点覆盖）上测 $\Delta(G{+}v)\succeq_{\rm coeff}\Delta(G)$：$400$ 个稀疏随机图（$n\le8$、$m\le13$）+ $600$ 个稠密随机图（$n\le8$、$m\le15$）+ 具名例 $K_4\to K_5$、$K_{3,3}\to K_{3,3}+$全邻域点，全部零违例（`logs/vertex_mono_general.log`、`vertex_mono_dense.log`、`vertex_mono_hand.log`）。
逻辑位置：该单调性若对一切图成立，则只删非终端顶点的归纳（基例：三顶点图 $\Delta\in\{0,t+t^2,t+2t^2\}\succeq0$）即给出 $\Delta\succeq_{\rm coeff}0$ 对一切图，由 R1828-A 的 $\mathrm{Cov}(e,f)=-t^2\Delta/Z^2$ 即 Kahn $k=2$。故它**不是辅助引理，而与主靶同强**：若 Kahn $k=2$ 确实开放（H-p），则其首个反例必在 $n\ge9$（$n\le8$ 已大量测试）。
读法与用途：把“找 Kahn 的薄弱点”具体化为“找顶点加点单调性的首个反例”，并给出搜索判据（$\Delta(G{+}v)-\Delta(G)$ 的负系数）。
对照：R1914-A 的**代数版**（任意 $c\succeq0$）已假（$77/400$）；本条说明图论版在 $n\le8$ 全真，故 R1914-A 的可达锥限制在 $n\le8$ 内尚不显现。
主靶不变；本条登记为“同强替换靶”，不改变 $(BL)$ 的当前状态。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1937-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）；新登记“同强替换靶”：顶点加点单调性 $\\Delta(G{+}v)\\succeq\\Delta(G)$（$n\\le8$ 的 $1000+$ 例零违例；若对一切图成立即证 Kahn $k=2$，否则首个反例在 $n\\ge9$）。'
            'VC-3 整族与 VC-4 八 $T$-族的 $(BL)$ 经 R1933-A/R1935-A 归约到相容对 $B_f\\succeq0$（R1936-A 的纯代数路线 no-go）。'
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
    assert lines[6].startswith('最新 R = R1936-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1937 + '\n' + INSERT_ANCHOR)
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
