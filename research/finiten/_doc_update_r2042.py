import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2042.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2042-A（四型叶族的"逐 gadget 乘积模型"判否：跨 gadget 长路径反例 D-332）.**
(i) 判否（D-332）：把四型叶族里每个"两臂叶"（叶 $x$ 连到两中心，如路径 $u$- $x$- $v$）看成独立的配对 gadget，并假设五点计数可按 gadget 的 Boolean 状态做传递闭包后相乘——此模型为假。反例：$H=C_6=(u,x,v,y,w,z,u)$，取森林 $F=\{ux,zw,wy,yv\}$，每个 gadget 至多用一条边（故无 gadget"完全使用"），但 $u\,z\,w\,y\,v$ 是长 $5$ 的路径，使 $u\sim v$ 连通。故"未完全使用的 gadget 不影响连接"不成立。
(ii) 抽象恒等式（仅作对照，`PROVED`）：在三个独立 Boolean 变量上（权重 $A_i$ 表示"不连"、$B_i$ 表示"连"，并扣除"三者同时为 $1$"的 $B_1B_2B_3$ 项），sympy 给
$$T=A_1^{2}A_3^{2}B_2\,(A_2+B_2),$$
即该抽象模型下 $T\succeq0$，等号当 $A_1A_3B_2=0$。但由 (i)，该式不适用于真实四型叶族：$C_6$ 上 $T$ 恰有 $144$ 个单项且零负，与该式的 $144$ 个单项不相等（逐项比对失败）。
(iii) 判决：四型叶族的纸面口必须用真的路径计数（含跨 gadget 的长路径），不能靠"gadget 乘积 + 闭包"；这与 R2039-A 的"取等族要求精确对消"、以及 R2038-A 的"四项加强全判否"同向。
状态：(i)(ii) 判否与抽象恒等式（含显式反例与 sympy 核对）；(iii) 路线判决；$T$ 纸面口不变（XB 与四型叶族）；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2041-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2041-A', '最新 R = R2042-A')
    ins_old = '剥叶引理与"四型叶参数族"显式化（门 $192/192$；R2041-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '四型叶族的 gadget 乘积模型判否（跨 gadget 长路径反例 D-332；R2042-A）；')
    stats_old = '文档统计：3022 行 / 722159 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2042-A'))


if __name__ == '__main__':
    main()
