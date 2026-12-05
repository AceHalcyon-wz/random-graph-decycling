import io, shutil

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1960fix.md'

OLD = r'''`CONJECTURAL`（比值门）：对一切相邻非桥对（$G-e-f$ 连通）有
$$\frac{H_0\,[Q(G-e)+Q(G-f)]}{B\,\vert Q(G)+Q(G-e-f)-Q(G-e)-Q(G-f)\vert}\ \ge\ \frac{40}{21},$$
等号仅在 $K_4$；等价地 $H_1\ge\frac{19}{40}H_0[Q(G-e)+Q(G-f)]$。它强于 GAP-93 的第二壳，且常数有精确取等例。
'''

NEW = r'''`CONJECTURAL`（比值门）：对一切相邻非桥对（$G-e-f$ 连通且 $H_0>0$）有
$$\frac{H_0\,[Q(G-e)+Q(G-f)]}{B\,\vert Q(G)+Q(G-e-f)-Q(G-e)-Q(G-f)\vert}\ \ge\ \frac{40}{21},$$
等号仅在 $K_4$；$n=5$ 的穷举最小比值 $864/451$（$K_5$ 去两边），$2$-连通 $n\le10$ 的爬山搜索（$2$-连通过滤、$H_0>0$）同样以 $864/451$ 为最小，故 $40/21$ 只由 $K_4$ 取到。不等式形态 $H_1\ge\frac{19}{40}H_0[Q(G-e)+Q(G-f)]$ 对 $H_0=0$ 亦成立（此时由 arXiv:2610.00549 的 Lemma 4.7 给 $H_1\ge0$）。它强于 GAP-93 的第二壳，且常数有精确取等例。
'''


def main():
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    assert t.count(OLD) == 1, t.count(OLD)
    t = t.replace(OLD, NEW)
    stats_old = '文档统计：2065 行 / 561717 B。'
    assert t.count(stats_old) == 1
    t = t.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    for _ in range(40):
        tt = t.replace('@@L@@', str(L)).replace('@@B@@', str(B))
        L2 = tt.count('\n') + 1
        B2 = len(tt.encode('utf-8'))
        if (L2, B2) == (L, B):
            break
        L, B = L2, B2
    t = tt
    assert '@@' not in t
    assert t.count('|') == 0
    assert t.count('$$') % 2 == 0
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_lines, L, L - old_lines))
    print('bytes %d -> %d delta %d' % (old_bytes, B, B - old_bytes))


if __name__ == '__main__':
    main()
