import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2037.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2037-A（$3$-连通图上的三顶点形门：$30$ 个三元组零负、分拆恒等式 $30/30$）.**
门（`conn3b_2037.py`）：从 $K_4$ 出发反复做"新增顶点并连到 $3$ 个已有顶点"（该操作保 $3$-连通），得 $n=5$（$m=9$）与 $n=6$（$m=12$）的 $16$ 张 $3$-连通图；每张取至多 $3$ 个满足 $uv,vw\notin E(H)$ 的三元组，共 $30$ 例：$\Delta_3$ 逐单项零负，且分拆恒等式 $\Delta_3=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$ 逐项相等 $30/30$。
注（工程）：早前后台尝试用"随机抽图再显式核验 $3$-连通"，但密度下界取错（$n=9$ 需 $m\ge14$，脚本只取到 $12$），$550$ s 内仅产出 $1$ 张图即判失败；改用上述构造法后正常。该失败不影响本条读数。
读法：三顶点形在"$3$-连通孤岛"内同样零负，说明新形并未把困难换个说法藏起来；而分拆恒等式是纯代数恒等式，与图类无关（已由 R2036-A 证）。
状态：门 `COMPUTATIONALLY_VERIFIED`；恒等式 `PROVED`（R2036-A）；MTP 仍 `CONJECTURAL`，纸面口 = 分拆形右端 $\succeq0$；主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2036-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2036-A', '最新 R = R2037-A')
    ins_old = '充分条件 $Z_{uw}^2\\succeq Z_5Z_1$ 判否 D-328；R2036-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '三顶点形在 $3$-连通图上门 $30/30$（R2037-A）；')
    stats_old = '文档统计：2973 行 / 711873 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2037-A'))


if __name__ == '__main__':
    main()
