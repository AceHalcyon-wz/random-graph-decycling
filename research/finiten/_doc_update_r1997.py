import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r1997.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1997-A（$(BL^+)$ 的素块基例表与主靶的最终归约形态）.**
对素块（$3$-连通图与圈）逐一验证 R1996-A 所需的三系数 $A$、$2A-B$、$A-B+C$。门（全部终端对的随机子样 $\times$ $(BL)$ 定义域内的全部或随机三元组，逐位精确）：
$$K_4:\ 432/432;\quad K_5:\ 480/480;\quad K_{3,3}:\ 480/480;\quad \mathrm{Petersen}:\ 200/200;\quad W_5:\ 640/640;\quad Q_3:\ 320/320$$
（每条均为三个系数各若干例）。合计 $2552$ 个三元组、$7656$ 条系数级不等式零违例。圈已由 R1983-A 的闭式覆盖（$Z_{C_\ell}=(1+t)^\ell-t^\ell$、$R_{C_\ell}=t^\ell$ 使三系数显式非负）。
归约（`PROVED` 链，条件于基例）：设 $G$ 为 $2$-连通图，取其 2-和/SPQR 分解。若三标记边同属一个素块 $P$，沿分解树逐次剥离无标记块，由 R1996-A 把 $(BL^+)$ 从 $P$ 传到 $G$，取 $\lambda=0$ 即得 $(BL)$ 于 $G$。若标记边跨块，用 R1992-A 的分裂公式（$(e;fg)$：$D_1D_2$；$(ef;g)$：三项 $B$ 形）。割点情形已由 R1994-A 完全归约。
故 $(BL)$ 对一切 $2$-连通图 $\Longleftarrow$ $(BL^+)$ 于一切 $3$-连通图 $+$ 跨块分裂不等式（$D_1,D_2$）。主靶形态由此从“一般图统一恒等式”收窄为“$3$-连通图上的 $\mathbb{N}[t,\lambda]$-成员性”。
状态：基例表为门（非证明）；$(BL^+)$ 于一般 $3$-连通图开；跨块 $D_2$ 为门。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1996-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1996-A', '最新 R = R1997-A')
    ins_old = '（$120/120$；R1996-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$(BL^+)$ 素块基例表（$K_4$ $432$、$K_5$ $480$、$K_{3,3}$ $480$、Petersen $200$、$W_5$ $640$、$Q_3$ $320$，三系数全零违例）与最终归约：$(BL)$ 全 $2$-连通 $\\Longleftarrow$ $(BL^+)$ 全 $3$-连通 $+$ 跨块 $D_1,D_2$（R1997-A）；')
    stats_old = '文档统计：2533 行 / 639766 B。'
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
    print('counts R1997-A', t.count('R1997-A'))

if __name__ == '__main__':
    main()
