import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2008.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2008-A（轮族 $W_5$–$W_9$ 的 $(BL^+)$ 门与 Tutte 轮定理路线评估）.**
轮图 $W_n$（$n$ 个轮缘点加一个轮毂）在 $(BL)$ 定义域内逐位核验：$W_5$ $8/8$、$W_6$ $12/12$、$W_7$ $10/10$、$W_8$ $10/10$、$W_9$ $10/10$（共 $50/50$），$A$、$2A-B$、$A-B+C$ 三系数全非负。
特征函数备忘：$Z_{W_n}=\sum_{F\in{\rm For}(C_n)}t^{\vert F\vert}\prod_{C}(1+t\vert C\vert)$（轮缘森林的每个分量至多挂一根辐条，否则与轮毂成圈）——可作为轮族符号化的入口。
路线评估：Tutte 轮定理（每个 $3$-连通图由轮经“加边＋顶点分裂”得到）若可用，轮族基例即覆盖全部 $3$-连通图；但加边单调性对 $\Phi$ 已知失效（D-282），故该路线需要“顶点分裂下 $\Phi$ 的显式变换”而非常规单调性；当前无此变换。
状态：轮族门 `PROVEN`（引擎，$50/50$）；轮定理路线 `OPEN`（缺分裂变换）。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2007-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2007-A', '最新 R = R2008-A')
    ins_old = '（R2007-A）'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '；轮族 $W_5$–$W_9$ $(BL^+)$ $50/50$（轮定理路线评估；R2008-A）')
    stats_old = '文档统计：2624 行 / 657529 B。'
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
    print('counts R2008-A', t.count('R2008-A'))

if __name__ == '__main__':
    main()
