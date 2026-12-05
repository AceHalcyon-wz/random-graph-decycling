import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1986.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1986-A（$\theta$ 族：森林多项式的容斥闭式、族穷举门与位置无关性）.**

容斥闭式（PROVED）：$\Theta(a,b,c)$ 为两条分支点间三条内点不交路径（长度 $a,b,c$），则三个“两路径全取”事件两两并集皆为全部边，故
$$Z_{\Theta(a,b,c)}=(1+t)^{a+b+c}-t^{a+b}(1+t)^{c}-t^{a+c}(1+t)^{b}-t^{b+c}(1+t)^{a}+2t^{a+b+c}.$$
门：$a,b,c=1$–$5$ 全部 $125$ 例逐位精确。

族穷举门：$\Theta(a,b,c)$、$a,b,c\in[2,4]$（$n=5$–$10$）、全部相邻对 $(e,f)$ 与全部合法 $g$（$g\ne uw$）：$2322$ 例 $\Phi\succeq0$ 零违例。这是首个非圈的 $2$-连通族门。

位置无关性（观测）：固定 $e,f$ 在一条路径上时，$\Phi$ 只依赖 $g$ 落在哪条路径，不依赖 $e,f,g$ 在路径内的位置（$\Theta(4,3,3)$、$\Theta(3,4,3)$ 上逐路径只有一个取值）。具体值例：
（a）$\Theta(4,3,3)$、$g$ 在与对同一路径：$\Phi=2t^{4}(1+t)(1+2t)^2(t^2+t+1)(3t^2+3t+1)^2$；
（b）$g$ 在另一路径：$\Phi=t^{4}(1+t)^2(3t^2+3t+1)(20t^5+43t^4+49t^3+30t^2+9t+1)$；
（c）$K_{2,3}=\Theta(2,2,2)$、$g$ 不在对所在路径：$\Phi=t(1+2t)(12t^3+14t^2+7t+1)$。

状态：$Z_\Theta$ 容斥式 `PROVED`；族门 `COMPUTATIONALLY_VERIFIED`；$\Theta(a,b,c)$ 的一般闭式仍开——符号推导（把 $Z_\Theta$ 代入纯-$H$ 括号）出现指数记账误差（在 $a,b,c$ 符号下产生 $t^{a-7}$ 类负指数），需先固定一条路径长度再符号化。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1985-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1985-A', '最新 R = R1986-A')
    ins_old = 'R1985-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\theta$ 族 $Z$ 容斥闭式与 $2322$ 例族门（R1986-A）；')
    stats_old = '文档统计：2352 行 / 610432 B。'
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
    print('counts R1986-A', t.count('R1986-A'))


if __name__ == '__main__':
    main()
