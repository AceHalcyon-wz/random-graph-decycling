import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1946.md'

R1946 = r'''**R1946-A（VC-4 的四投影同时正性与分解 no-go；COMPUTATIONALLY_VERIFIED$+$no-go）.**
观测：随机 VC-4 图（4-覆盖 $\{u,v,w,z\}$，其余顶点接该四元任意子集，另加覆盖内随机边；$n\le7$、$m\le11$）上四个三终端投影 $(u,v,w),(u,v,z),(u,w,z),(v,w,z)$ 的 $\Delta$ 全部系数级非负：$282$ 图 $\times4$ 投影零违例（`research/finiten/vc4_proj_lp.py`）。故“四投影同时正性”在样本内成立，可作为 VC-4 归纳的目标不变量。
归纳不闭合（结构性）：星形算子不能跨投影迁移——新顶点 $x$ 接 $S$ 时，在投影 $(u,v,z)$ 之类三元上 $x$ 可能连到不在该三元内的盖点（如 $w$），此时五态星形引理（R1938-A）不适用；故“维护四投影同时正性”的归纳在第一步即断。
代数分解 no-go：以四个投影 $\Delta$ 为生成元做线性规划（求 $\alpha_a(t)$ 使 $D-\sum_a\alpha_aQ_a$ 在 $15$ 个状态符号非负锥上系数非负），单点邻接 $S=\{u\}$ 与 $S=\{z\}$ 可行（已被 R1938-A 覆盖），其余 $6$ 个多邻接 $S$（$\{u,z\},\{w,z\},\{u,v,z\},\{u,w,z\},\{u,v,w,z\},\{v,w,z\}$）全部不可行。
后果：VC-4 一般族的 $\Delta\succeq0$ 不能由“四投影正性 $+$ 投影 $\Delta$ 的线性组合分解”闭合；现有两条 no-go（$15$ 态单 $\Delta$ 分解，R1939-A；四投影组合分解，本条）把可行证明形态进一步限定为“含跨投影混合项或跨状态二次量”。VC-4 一般族（$16$ 类邻域）仍 OPEN。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1946-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 已成块级闭环（简单/多重图）：$\\Delta\\succeq_{\\rm coeff}0$ 与 $(BL)$ 无条件（R1939-A/R1940-A/R1944-A），叶剥离扩到“核为 VC-3”（R1943-A），割点乘性扩到“含 $g$ 的块为 VC-3”（R1945-A）。'
            'VC-4 一般族仍 OPEN：新增四投影同时正性观测（$282/282$）与分解 no-go（多邻接 $S$ 全不可行，R1946-A）；连同 R1939-A 的 $15$ 态 LP no-go 与 R1941-A 的链式 no-go，可行证明形态被限定为“含跨投影混合项”。'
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
    assert lines[6].startswith('最新 R = R1945-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1946 + '\n' + ANCHOR_R)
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
