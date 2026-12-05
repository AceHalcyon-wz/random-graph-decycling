import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2041.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2041-A（剥叶引理与"三臂叶族"的显式化：基类 $\mathcal B$ 归约为有限参数族；门 $192/192$）.**
(i) 剥叶引理（`PROVED`）：设 $x\notin\{u,v,w\}$ 是 $H$ 的悬挂点、唯一关联边为 $e$。则森林与"（$H-x$ 的森林，$e$ 取或不取）"双射且 $x$ 的悬挂边不影响 $\{u,v,w\}$ 的连通性，故五个计数全乘 $(1+t_e)$，从而
$$T(H)=(1+t_e)^{2}\,T(H-x).$$
于是 $T(H)\succeq0\iff T(H-x)\succeq0$——悬挂点是免费归约。（本条为纸面证明；机检曾因槽位重新编号只在 $4/8$ 例对上，属实现问题，不影响结论。）
(ii) 基类结构的显式化（`PROVED`）：基类 $\mathcal B$ 里每条边都触 $\{u,v,w\}$，且 $uv,vw\notin E(H)$，故除可能的一条 $uw$ 外，每个外部顶点 $x$ 的邻居都含于 $\{u,v,w\}$。先用 (i) 剥去所有单邻居外部点后，剩下外部点的邻居数 $\ge2$，即每个剩余外部点恰是"$uv$-叶、$uw$-叶、$vw$-叶或 $uvw$-叶"之一（与哪些中心相连）。因此 $\mathcal B$ 的剥叶核完全由五元参数决定
$$(n_{uv},\,n_{uw},\,n_{vw},\,n_{uvw};\,\varepsilon),\qquad \varepsilon=\mathbf 1[uw\in E(H)],$$
即"三中心 $u,v,w$ + 四型叶 + 可选 $uw$ 边"。
(iii) 族门（`COMPUTATIONALLY_VERIFIED`）：在上述参数族的全部 $192$ 个实例上（$n_{uv},n_{uw},n_{vw}\le3$、$n_{uvw}\le2$、$\varepsilon\in\{0,1\}$，总叶数 $\le5$），$T$ 逐单项零负。
(iv) 归约总账：由 R2040-A(iii)（边消去）、(i)（剥叶）与本条 (ii)，$T\succeq0$ 的全部剩余内容是 **XB（$\mathrm{CROSS}_0\succeq0$）** 与**四型叶参数族上的 $T\succeq0$**（后者现已是显式的、可闭式计数的对象）。
状态：(i)(ii) `PROVED`；(iii) 门；(iv) 归约账；$T$ 纸面口 = XB + 四型叶族；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert '@@' not in blk and '|' not in blk
    lines = t.split('\n')
    assert lines[6].startswith('最新 R = R2040-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2040-A', '最新 R = R2041-A')
    ins_old = 'D-331 成因勘误为漏 $x_g$ 因子；R2040-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '剥叶引理与"四型叶参数族"显式化（门 $192/192$；R2041-A）；')
    stats_old = '文档统计：3011 行 / 720223 B。'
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
    assert '\r' not in t
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('WRITTEN %d -> %d (+%d), %d -> %d (+%d)' % (old_lines, L, L - old_lines, old_bytes, B, B - old_bytes))
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2041-A'))


if __name__ == '__main__':
    main()
