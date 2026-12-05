import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2000.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2000-A（no-go：矩阵森林定理给的是“有根”森林，不能用于 $Z$；$K_n$ 决定性路线判死）.**
矩阵森林定理 $\det(I+tL_G)=\sum_{F\ \text{有根森林}}t^{\vert F\vert}$ 计数的是每个分量带一个根的有根森林，而本课题的 $Z_G=\sum_{F\ \text{森林}}t^{\vert F\vert}$ 是无根计数。最小反例：单边 $Z=1+t$ 而 $\det(I+tL)=1+2t$。$K_5$ 缩一边后的多重图（$A$–$2,3,4$ 各双边的四顶点图）上：$Z_{\rm brute}=1+9t+33t^2+50t^3$，而 $\det(I+tL)$（等价地按部分大小 $s$ 的商矩阵 $n\,{\rm diag}(s)-ss^{\sf T}$ 的公式 $\prod_i(1+tns_i)(1-t\sum_i s_i^2/(1+tns_i))$）给 $1+18t+105t^2+200t^3$。故一切以 $\det(I+tL)$ 为工具的 $Z$ 计算（含“$Z_{K_n}=(1+nt)^{n-1}$”一类）都只对有根森林成立，不得进入 $(BL)$ 证明链——引擎注记 D-315。
正面替代：$Z_{K_n}$ 的无根计数须用显式森林数 $F(n,k)$（$K_4,K_5,K_6$ 的 $(BL^+)$ 三系数已由子集引擎暴力核验：R1997-A 的 $432/480/480$）。本条的机器对照（$\det$ vs 暴力）即其门：两式在 $K_5/e$ 上逐位不等，无可修补的标量因子。
状态：no-go `PROVED`（概念性）；$(BL^+)$ 的 $K_n$ 一般证明仍开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1999-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1999-A', '最新 R = R2000-A')
    ins_old = '（三组各 $117/117$；R1999-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；no-go：$\\det(I+tL)$ 只给有根森林、$K_n$ 决定性路线判死（D-315；R2000-A）')
    stats_old = '文档统计：2566 行 / 646324 B。'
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
    print('counts R2000-A', t.count('R2000-A'))

if __name__ == '__main__':
    main()
