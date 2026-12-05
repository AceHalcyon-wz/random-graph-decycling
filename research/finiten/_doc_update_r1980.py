import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1980.md'
ANCHOR6 = '## 6 严格下界机器'
ANCHOR12 = '## 12 当前状态、依赖地图与下一步'

RBLOCK = r'''**R1980-A（割边 $g$ 的 $(BL)$ 闭式：$\Delta_{ef}(X+xg)=(1+xt)^2\Delta_{ef}(X)$，$\tau=2\Delta(X)$，$S_k=2(H_k+H_{k+1})$；门 $177/177$）.**

设 $X$ 不连通、$g$ 是连接两分量 $C_1\ni\{u,v,w\}$ 与 $C_2$ 的割边（在 $H=X+g$ 中）。则对每个 $Y\subseteq\{e,f\}$，$g$ 的像在 $(X+xg)/Y$ 中仍是悬挂边（$C_2$ 只经 $g$ 附着），故
$$Z_{(X+xg)/Y}=(1+xt)\,Z_{X/Y}\qquad\Longrightarrow\qquad \Delta_{ef}(X+xg)=(1+xt)^2\Delta_{ef}(X).$$
门：随机不连通 $X$（$C_1$ 含终端）与割边 $g$，恒等式 $177/177$ 精确。

推论：$\tau=2\Delta(X)$（$x$-系数 $2t\Delta/t$），且 $\Delta(X)=Z(C_2)^2\Delta(C_1)$，故
$$S_k=2\big(H_k(X)+H_{k+1}(X)\big)=2Z(C_2)^2\big(H_k(C_1)+H_{k+1}(C_1)\big);$$
即割边 $g$ 的 $(BL)$ 归约到较小分量 $C_1$（$\vert C_1\vert\le n-1$）的逐壳非负，且 $\tau\succeq0$ 在此情形等价于 $\Delta(C_1)\succeq0$（Kahn）。

定位：$g$ 为割边时 $H$ 非 $2$-边连通，R1878-A 的割点乘性已把核心送到 $2$-连通；本条的用途是给归纳补上“$H-g$ 不连通”这一端点，并把 $g$-权路径 $x\in[0,1]$ 的两端在退化情形显式化（$x=0$ 与 $x=\infty$ 同一 $\Delta$ 的伸缩）。局限：不触及 $2$-连通核心；门只到 $n\le9$。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1979-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1979-A', '最新 R = R1980-A')
    ins_old = '（R1979-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, '（R1979-A）；割边 $g$ 的闭式 $\\Delta_{ef}(X{+}xg)=(1+xt)^2\\Delta_{ef}(X)$、$\\tau=2\\Delta(X)$、$S_k=2(H_k+H_{k+1})$ 把 $(BL)$ 的“$H-g$ 不连通”端点归约到较小分量（门 $177/177$，R1980-A）；')
    stats_old = '文档统计：2266 行 / 599060 B。'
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
    print('counts R1980-A', t.count('R1980-A'))


if __name__ == '__main__':
    main()
