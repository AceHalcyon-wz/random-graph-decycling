import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1981.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1981-A（$\Phi$ 的三项括号恒等式：$(BL)$ 主泛函等于纯 $H$ 的 Plücker 括号；门 $364/364$）.**

取直接式（R1933-A）$\Phi(H,g):=[\Delta_{ef}(H)-\Delta_{ef}(H-g)+t^2\Delta_{ef}(H/g)]/t$，$e=uv$、$f=vw$、$g\ne uw$。则
$$\Phi(H,g)=Z_{H/e}Z_{H/fg}+Z_{H/f}Z_{H/eg}-Z_{H/g}Z_{H/ef}-Z_HZ_{H/efg},$$
右端只含 $H$ 的森林多项式，删图 $H-g$ 与收缩图 $H/g$ 都不再显式出现。门：随机 $n=5$–$8$、$364/364$ 精确（直接式 vs 纯-$H$ 括号）。

推论：$(BL)\iff$ 该纯-$H$ 括号 $\succeq0$，即 R1979-A 的 $\mathrm{T3}$；于是 R1979-A 的 $\mathrm{T3}$ 门（$656+866$ 例）就是 $(BL)$ 的直接证据，而“无邻接 $13/503$ 反例”说明该括号式仅在 $e,f$ 相邻（即 $(BL)$ 定义域）成立。R1965-A 的逐壳分解因此可写成 $[t^{2n-4-k}](t\cdot\text{纯-}H\text{括号})=H_k(H)-H_k(H-g)+H_k(H/g)$。

引擎注记（D-313）：`phi_convention.five_term` 与 `contract_full` 配套时满足 $t\cdot\Phi=\Delta(H)-\Delta(H-g)+t^2\Delta(H/g)$（自检通过），但用临时并查集自建的像标号在部分样本上与直接式不符；凡用 `five_term` 的门须以 `contract_full` 的标号为准，或直接用本条的纯-$H$ 括号式（无标号歧义）。

状态：恒等式 `PROVED`；$(BL)$ 仍开（等价于该括号的系数非负）。局限：纯-$H$ 形式仍是四个乘积之差，无可用的逐项非负分解（R1978-A 的 $E_i$ 判否即此）；门只到 $n\le8$。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1980-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1980-A', '最新 R = R1981-A')
    ins_old = '（门 $177/177$，R1980-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\Phi(H,g)$ 等于纯-$H$ 三项括号 $Z_{H/e}Z_{H/fg}+Z_{H/f}Z_{H/eg}-Z_{H/g}Z_{H/ef}-Z_HZ_{H/efg}$（门 $364/364$，$(BL)\\iff$ 该括号 $\\succeq0$，R1981-A）；')
    stats_old = '文档统计：2278 行 / 600570 B。'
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
    print('counts R1981-A', t.count('R1981-A'))


if __name__ == '__main__':
    main()
