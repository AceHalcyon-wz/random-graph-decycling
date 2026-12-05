import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2003.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2003-A（$K_7$ 的 $(BL^+)$ 批量门与 $(BL^+)$ 2-和传播的端到端验证）.**
(i) $K_7$（$m=21$）：固定 $e=(0,1)$、$f=(1,2)$，$g\in\{(3,4),(1,3),(0,3),(2,3),(0,4)\}$（依次为 $g$ 与 $v$ 不交、接 $v$、接 $u$、接 $w$、接 $u$），端子 $s,t\in\{(5,6),(3,4),(0,3)\}$，去掉 $st$ 与标记边重合的退化组合后共 $13$ 组；子集引擎逐位核验 $A$、$2A-B$、$A-B+C$ 全部 $\succeq0$——$13/13$。故 $K_7$ 在被测配置族上 $(BL^+)$ 成立（覆盖 $g$ 与对的多种邻接形态）。
(ii) 传播端到端：取基座 $K_4$、$K_5$、$K_{3,3}$（均已 $(BL^+)$）与随机无标记 2-和块 $G_2$ 胶合，对基座内 $(BL)$ 定义域三元组逐一核验复合图的 $A,2A-B,A-B+C$：$20+20+20=60$ 组全部 $\succeq0$——R1996-A 传递定理的端到端确认。
状态：两条均为门（引擎）；$(BL^+)$ 于一般 $3$-连通图仍开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2002-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2002-A', '最新 R = R2003-A')
    ins_old = 'R2002-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$K_7$ $(BL^+)$ 批量 $13/13$ 与 2-和传播端到端 $60/60$（R2003-A）')
    stats_old = '文档统计：2589 行 / 650277 B。'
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
    print('counts R2003-A', t.count('R2003-A'))

if __name__ == '__main__':
    main()
