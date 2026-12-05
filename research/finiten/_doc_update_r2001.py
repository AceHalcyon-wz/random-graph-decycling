import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2001.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2001-A（临界维数 $n=7$：$K_7$ 的 $(BL^+)$ 与退化端子注记）.**
$K_7$（$m=21$），取 $e=(0,1)$、$f=(1,2)$、$g=(3,4)$（$g$ 与 $u,v,w$ 不交），端子 $s=5,t=6$。子集引擎逐位精确：
$$A=[0,2,82,1534,16996,121910,584864,1854944,3596698,3294172]\ \succeq0\quad(\deg 9=2\cdot7-5),$$
$$2A-B=[0,4,164,2976,30264,189732,748524,1747928,1882384]\ \succeq0,$$
$$A-B+C=[0,2,82,1440,13266,69916,205800,268912]\ \succeq0.$$
这是 $n=7$（Kahn $k=2$ 反例的首个可能维数）上的首个 $(BL^+)$ 数据点：$K_7$ 在该配置下 $(BL^+)$ 成立。
退化注记：若端子取 $s=u,t=v$（符号 $st$ 边与 $e$ 平行），则 $2A-B$ 与 $A-B+C$ 恒为零——$\lambda$-位移在 $Z_S(\lambda)$ 与 $R_S(\lambda)$ 中抵消，$\lambda$-族退化；故 $(BL^+)$ 的检验必须避开 $st\in\{e,f,g\}$ 的端子（本条取 $s=5,t=6$ 即非退化）。
状态：$K_7$ 单配置 `PROVEN`（引擎）；一般 $3$-连通图的 $(BL^+)$ 仍开。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2000-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2000-A', '最新 R = R2001-A')
    ins_old = '（D-315；R2000-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；$K_7$ 首个 $(BL^+)$ 数据点（三系数非负）与 $st$ 平行退化注记（R2001-A）')
    stats_old = '文档统计：2571 行 / 647686 B。'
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
    print('counts R2001-A', t.count('R2001-A'))

if __name__ == '__main__':
    main()
