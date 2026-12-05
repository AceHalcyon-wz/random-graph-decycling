import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1988.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1988-A（$\theta$ 族两切片：$g$ 在对所在路径时 $\Phi$ 精确整除旁观圈的 $Z$，商系数全非负）.**

设 $\Theta(a,b,c)$、$e,f$ 在路径 $P_1$ 上。按 $g$ 的位置分两切片：
（甲）$g$ 在 $P_1$（即与对同路径）：$\Phi$ 被旁观圈 $P_2\cup P_3$ 的森林多项式 $Z_{C_{b+c}}=(1+t)^{b+c}-t^{b+c}$ 精确整除，
$$\Phi=Q\cdot Z_{C_{b+c}},\qquad Q\in\mathbb{N}[t];$$
门：$a,b,c\in[2,5]$、$a\ge3$ 共 $48$ 例，整除 $48/48$、商系数全非负 $48/48$。商例：$(4,3,3)$ 给 $Q=2t^4(1+t)(1+2t)(3t^2+3t+1)$；$(5,3,3)$ 给 $2t^5(1+t)^2(1+2t)(3t^2+3t+1)$；$(5,2,3)$ 给 $t^4(1+t)^2(1+2t)(5t^2+4t+1)$；$b=c=2$ 给 $2t^{a-1}(1+t)^{a-3}(1+2t)^2$。
（乙）$g$ 在 $P_2$ 或 $P_3$：$\Phi$ 不被 $Z_{C_{b+c}}$ 整除（$0/64$）；此时 R1986-A 的族门仍零违例，但无此因子。

读法：$Z_{C_{b+c}}$ 恰是“不含对的那条圈”的森林多项式，故（甲）切片说明 $(BL)$ 泛函整体携带“旁观圈”；这与 R1980-A（割边）、R1984-A（异块）同属“旁观部分整体因子化”的现象。剩余的单变量问题：商 $Q$ 的一般形式与其非负性（$48/48$ 已成立）。

状态：整除与商非负 `COMPUTATIONALLY_VERIFIED`（切片内）；一般证明仍开。局限：仅 $\theta$ 族甲切片；乙切片与更高圈秩无分解。主靶不变。(@@DL@@ 行，@@DB@@ B)

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_lines = t.count('\n') + 1
    old_bytes = len(t.encode('utf-8'))
    bl = bb = 0
    for _ in range(30):
        blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
        nl, nb = blk.count('\n'), len(blk.encode('utf-8'))
        if (nl, nb) == (bl, bb):
            break
        bl, bb = nl, nb
    blk = RBLOCK.replace('@@DL@@', str(bl)).replace('@@DB@@', str(bb))
    assert '@@' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R1987-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1987-A', '最新 R = R1988-A')
    ins_old = 'R1987-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\theta$ 族甲切片 $\\Phi=Q\\cdot Z_{C_{b+c}}$（商系数全非负，$48/48$；R1988-A）；')
    stats_old = '文档统计：2378 行 / 613488 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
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
    print('rblock annotation', bl, bb)
    print('counts R1988-A', t.count('R1988-A'))


if __name__ == '__main__':
    main()
