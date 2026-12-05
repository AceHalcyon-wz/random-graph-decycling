import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2011.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2011-A（$D_2$ 的块分解：跨块消失与归结到 $D_1$）.**
设 $s$ 是割点、$f=(s,x)\in B_1$（$B_1$ 为 $s$ 处的一个块）。
(i) 若 $t\notin B_1$：$D_2\equiv0$。证明：块分解给 $Z=Z_{B_1}Z_{\rm rest}$、$R=Z_{B_1}R_{\rm rest}$（$s$–$t$ 路不能进出 $B_1$）、$R_f=Z_{B_1/f}R_{\rm rest}$ 等，四项两两相消。门：$200/200$ 例恒零。
(ii) 若 $t\in B_1$ 且 $g\notin B_1$：记 $G'=G\setminus{\rm int}(B_1)$、$D_{1,B_1}=Z_{B_1}R_{B_1,f}-R_{B_1}Z_{B_1,f}$（$B_1$ 内、终端 $(s,t)$、边 $f$ 的一阶量），则
$$D_2=2\,Z_{G'}\,Z_{G'/g}\,D_{1,B_1}.$$
证明：$Z=Z_{B_1}Z_{G'}$、$R=R_{B_1}Z_{G'}$；$f$ 的删缩在 $B_1$ 内、$g$ 的在 $G'$ 内，代入后 $ZR_{fg}=Z_gR_f$、$RZ_{fg}=R_gZ_f$，故剩 $2Z_{G'}Z_{G'/g}[Z_{B_1}R_{B_1/f}-R_{B_1}Z_{B_1/f}]$。数值核对：$B_1=C_3(0,1,2)$、$G'=C_3(0,3,4)\cup\{4,5\}$、$f=(0,2)$、$g=(3,4)$ 时 $D_2=[0,2,16,54,98,100,54,12]$ 与 $2(1+4t+6t^2+3t^3)(1+3t+2t^2)(t+t^2)$ 逐位相等。
推论：$D_2$ 的非平凡情形只剩“$f,g,t$ 同属一个块”；跨块时 $D_2$ 由 $D_1$ 完全控制——两条边界不等式不独立，$D_2$ 的关联域本质上是块上的 $D_1$。
状态：(i)(ii) `PROVED`（含数值核对）；同块三角色情形 `OPEN`。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2010-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2010-A', '最新 R = R2011-A')
    ins_old = '（R2010-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$D_2$ 块分解：跨块消失与 $D_2=2Z_{G\'}Z_{G\'/g}D_{1,B_1}$（R2011-A）')
    stats_old = '文档统计：2650 行 / 662183 B。'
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
    print('counts R2011-A', t.count('R2011-A'))

if __name__ == '__main__':
    main()
