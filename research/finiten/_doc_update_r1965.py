import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1965.md'

R1965 = r'''**R1965-A（$(BL)$ 的逐壳分解：$\Phi$ 的各壳 $=$ 三图的同壳带号和；第二壳电学显式；D-312）.**
由 R1933-A 的 $t\Phi=\Delta(H)-\Delta(H-g)+t^2\Delta(H/g)$ 逐系数读出：对每个 $k\ge0$，
$$[t^{2n-4-k}](t\Phi)=H_k(H)-H_k(H-g)+H_k(H/g),\qquad H_k(X):=[t^{2\vert V(X)\vert-4-k}]\Delta(X).$$
读数：$k=0$ 即 R1857-A 的顶壳 Schur 余（已证 $\ge0$）；$k=1$ 的每个 $H_1$ 由 R1959-A 是电学显式量 $A[Q_e+Q_f]-B[Q_G+Q_{ef}]$，故 $(BL)$ 的第二壳有闭式；$k\ge2$ 起需 $\tau_3$（电学墙，见 R1960-A）。于是 $(BL)$ 的证明责任按壳分裂为"顶壳已证 $+$ 第二壳的带号不等式 $H_1(H)+H_1(H/g)\ge H_1(H-g)$ $+$ 第 $\ge3$ 壳"。
门（五型引擎，五项形 $\Phi$）：$n=4..6$ 的 $36$ 个 $(H,g)$（$g$ 至多一个终端端点、收缩用像三元组）上逐壳恒等式 $36/36$；样本内 $t\Phi$ 的 $k=0,1,2$ 三壳全部 $\ge0$。
D-312（引擎口径陷阱）：`type_engine.polar5` 内部的 `2*E` 只对 numpy 数组是标量乘；传入 Python list 时 `2*E` 变成列表重复，输出静默错误（实测 K$_5$ 五项形 $[0,3,40,204,495,500]$ 对 polar5 输出 $[0,3,38,176,355,250,0,\dots,2,28,140,250]$）。凡传 list 的调用必须先转 numpy；本条的恒等式核对用五项形直接实现。主靶不变。(@@DL@@ 行，@@DB@@ B)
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
    assert lines[6].startswith('最新 R = R1964-A'), lines[6][:40]
    old_frontier = lines[6]
    assert text.count(INSERT_ANCHOR) == 1
    body = text.replace(INSERT_ANCHOR, R1965 + '\n' + INSERT_ANCHOR)
    assert body.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1964-A', '最新 R = R1965-A')
    stats_old = '文档统计：2103 行 / 570203 B。'
    assert frontier.count(stats_old) == 1, frontier[-80:]
    frontier = frontier.replace(stats_old, '文档统计：@@LINES@@ 行 / @@BYTES@@ B。')
    ins = '$(BL)$ 逐壳分解 $[t^{2n-4-k}](t\\Phi)=H_k(H)-H_k(H-g)+H_k(H/g)$（顶壳已证、第二壳电学显式、第 $\\ge3$ 壳需 $\\tau_3$；R1965-A），另记引擎陷阱 D-312；'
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
