import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1972.md'
ANCHOR = '## 6 严格下界机器'

BLOCK = r'''**R1972-A（审计：R1958–R1971 弧账本、索引与勘误状态）.**

账本：$14$ 块（R1958-A..R1971-A）各恰 $1$ 处齐备；$\S0.0$ 指 R1971-A；`research/README.md` 索引含 R1958–R1971 全部标签；文档 $2156$ 行 / $580\,246$ B、管道符 $0$、CR $0$、显示式定界符偶。
勘误状态：R1970-A 已重写为"浮点假反例撤回 $+$ 引擎门 $367/0$ $+$ 条件推论 $(BL)_1\Leftarrow[H_1$ 加边单调$]+[H_1\ge0]$"；全文唯一保留的"$2/208$"字样在该勘误块内（作为被撤回的伪值），不作有效结论。
分类：恒等式/结构 $5$ 条（R1958-A labeling 引理、R1959-A 第二壳电学式、R1961-A 任意边对的第二壳、R1965-A $(BL)$ 逐壳分解、R1970-A 条件推论）；门 $8$ 组（R1958/1960/1961/1963/1964/1966/1968/1971；累计新增机检约 $7.3\times10^4$ 例）；no-go/证伪 $4$ 条（R1958-A 假警报与 D-312、R1963-A 单调性归约、R1967-A 去假设闭式、R1969-A 目标函数方法学）；对抗审查 $2$ 处（R1958–R1962 与 R1963–R1966 弧，R1962/R1967 条）。
仍开：$H_1$ 加边单调（`CONJECTURAL`，$367/0+$对抗）、H1-DOM（$40/21$ 门）、$(BL)_{k\ge2}$ 的 $\tau_{k+1}$ 障碍、主靶平方和恒等式与 Kahn 全 $t$。主靶不变。(@@DL@@ 行，@@DB@@ B)
'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    # block annotation fixed point
    bl = bb = 0
    for _ in range(30):
        blk = BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = BLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R1971-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR) == 1
    t = t.replace(ANCHOR, blk + ANCHOR)
    assert t.count(old_frontier) == 1
    frontier = old_frontier.replace('最新 R = R1971-A', '最新 R = R1972-A')
    stats_old = '文档统计：2156 行 / 580246 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    ins = 'R1958–R1971 弧审计（$14$ 块齐备、门约 $7.3\\times10^4$ 例、勘误状态核对；R1972-A）；'
    anchor2 = '三条 no-go'
    assert frontier.count(anchor2) == 1
    frontier = frontier.replace(anchor2, ins + anchor2)
    t = t.replace(old_frontier, frontier)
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
    print('block annotation', bl, bb)


if __name__ == '__main__':
    main()
