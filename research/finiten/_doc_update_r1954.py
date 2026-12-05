import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1954.md'

R1954 = r'''**R1954-A（锥的删–缩递推与归约到双线性引理；PROVED-恒等式$+$门）.**
设 $G$ 为 $H'$（VC-3）上的锥、$e=z$–$y$ 为对准顶点的边、$T_y$ 为 $y$ 的终端邻域。三条读数：
(i) **PROVED**：$c(G{-}e)=M_{T_y}\,c(\mathrm{cone}(H'{-}y))$（$y$ 在 $G{-}e$ 中只邻终端，星形引理；门 $167/167$）。
(ii) $c(G/e)\ne c(\mathrm{cone}(H'{-}y))$：收缩把 $z$ 并入 $y$，$y$ 与原 $z$ 的终端边重叠成**平行边**（重数 $1{+}[t\in T_y]$）；故锥类须加宽为“多重边锥”（准顶点到终端/到各 $y$ 的重数）。门的方向性核对：$0/167$ 相等（预期失败）。
(iii) 需要的双线性正性 $B(c(G{-}e),c(G/e))\succeq0$：门 $167/167$（约定 $B(u,v)=Q(u{+}v)-Q(u)-Q(v)$）。
递推骨架：$\Delta(G)=\Delta(G{-}e)+2tB(c(G{-}e),c(G/e))+t^2\Delta(G/e)$。若多重边锥类满足 $\Delta\succeq0$（归纳）且双线性引理 $B(M_{T}v,v')\succeq0$ 成立（$v,v'$ 为多重边锥向量），则 $z$-枢纽类 $\Delta\succeq0$，经 R1949-A 即全 VC-4 的 $(BL)$。
现状：$B$ 在五型非负锥上**不**成立（符号核验：$S\ne\varnothing$ 时含负槽），只在可达/锥对上成立（同 R1936-A 现象）——故引理须在多重边锥的转移态上证明，不能降为代数不等式。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''

FRONTIER = ('最新 R = R1954-A。主靶不变：$(BL)$ 的 $\\Delta\\succeq0$（平方和形态）。'
            'VC-3 侧完全闭环且双证（R1940-A、R1948-A），多重图 R1944-A，扩域 R1943-A/R1945-A/R1947-A。'
            'VC-4 归约链：R1949-A（$z$-枢纽）$+$ R1953-A（辐条标记锥转移，$80/80$）$+$ R1954-A（删–缩递推，恒等式 $167/167$；$B$ 门 $167/167$，须在多重边锥态上证）。剩余缺口 $=$ 多重边锥类的双线性引理 $B(M_{T}v,v\')\\succeq0$。'
            '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A；四投影与四投影$+$合并投影分解 R1946-A）限定非归约路线的形态。'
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
    assert lines[6].startswith('最新 R = R1953-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(ANCHOR_R) == 1
    body = text.replace(ANCHOR_R, R1954 + '\n' + ANCHOR_R)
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
