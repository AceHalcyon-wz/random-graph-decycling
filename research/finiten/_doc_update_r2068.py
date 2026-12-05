import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2068.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2068-A（勘误：边消去恒等式在"触 $u$ 或 $v$"的边上不成立——R2059-A 的扩域收紧为基类 $v$-臂）.**
(i) 最小反例（$C_4$，边 $(0,1),(1,2),(2,3),(3,0)$，三点 $(u,v,w)=(0,1,2)$）：$g=(3,0)$（触 $u$）与 $g=(1,2)$（触 $v$）上
$$T(H)=T(H-g)+t_g^{2}T(H/g)+t_g\,\mathrm{CROSS}_0$$
不成立（差式分别有 $6$、$4$ 个单项）；而 $g=(2,3)$（触 $w$）与不触三点的边成立。
(ii) 影响与收紧：R2059-A 的"恒等式扩到臂型边"须收紧为"**基类 $uvw$-叶的 $v$-臂**"——该处正是 R2059-A 推导所用、且有 $3$ 例门；R2060-A/R2061-A 的"$\mathrm{XB}\iff$ 超可加 $\iff$ 逐边单调"等价相应只在"$g$ 不触 $u,v$（或仅触 $w$）"时适用。**全边口径的单调性本身仍由直接计算核验**（R2061-A、R2062-A、R2063-A、R2064-A 共 $22+$ 例，含全部边），故基准门不受本条影响。
(iii) 方法学：这是"辅助引理必须先过硬定义域断言"（规则二十一）的又一实例；判否以最小算例为准，不得以基类通过外推。
状态：(i) 反例；(ii) 收紧与影响；(iii) 读法；同块单调性纸面口不变；MTP 仍 `CONJECTURAL`。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2065-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2062-A', '最新 R = R2062-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    pass  # skip clause insert
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3242 行 / 760659 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2068-A'))


if __name__ == '__main__':
    main()
