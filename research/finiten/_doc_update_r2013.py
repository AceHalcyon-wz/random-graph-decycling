import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2013.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2013-A（三顶点多重图 MTP 闭式；深情形分解与单边交换判否）.**

(1) 三顶点多重图（`PROVED`）：$\vert V\vert=\{u,v,w\}$；$a$ 条 $uv$ 边（$e$ 为其中一条，其余权 $p_i$）、$b$ 条 $vw$ 边（$f$ 及其余 $q_j$）、$c$ 条 $uw$ 边（权 $r_k$）。记 $P=\sum p_i$、$Q=\sum q_j$、$R=\sum r_k$，则
$$\Delta_{ef}=R+R^2.$$
证明：三顶点多重图的森林 $=$ 每类至多取一条且不含三角形，故 $Z=(2+P)(2+Q)+R(3+P+Q)$、$Z_{G/e}=2+Q+R$、$Z_{G/f}=2+P+R$、$Z_{G/ef}=1$，代入 $\Delta=Z_eZ_f-ZZ_{ef}$ 得 $R(4+P+Q)+R^2-R(3+P+Q)=R+R^2$。门：$a,b\le3$、$c\le4$ 的 $40$ 例随机多重图逐单项精确。读法：$\Delta$ 只依赖“第三侧”$R$；这是“$\Delta$ 由 $u$–$w$ 替代结构控制”的首个带全参数的无限族（$c=0$ 时退化为森林上 $\Delta\equiv0$）。

(2) 深情形分解（`PROVED`）：由 R2012-A 的保 $\alpha$ 双射，$\Delta$ 的 $\alpha$-系数 $=\#\{I:e\notin F_2\}-\#\{II:u\sim v\ \text{in}\ F\}$。在 II 上定义单森林映射 $A:(F,F')\mapsto(F',(F\setminus\{e\})\cup\{f\})$；当 $F\setminus\{e\}$ 不连通 $v,w$ 时 $A$ 有定义、保 $\alpha$、像落在 $\{I:e\notin F_2\}$（门：全部非深对零失效，$K_4$ $480/480$、$W_5$ $152040/152040$、$K_{3,3}$ $74304/74304$、$C_5$ $280/280$）。故硬核精确化为**深-深情形**：$F\setminus\{e\}$ 同时连通 $u\sim v$ 与 $v\sim w$。计数占比：$K_4$ $672/1152$、$W_5$ $229720/381760$、$K_{3,3}$ $93312/167616$（约 $58$–$60\%$）。注意 $A$ 非单射（$F$ 与 $F\cup\{e\}$ 同像），故 $A$ 只给计数分解、不给注入。

(3) D-317（判否）：“单边交换”候选 $(F,F')\mapsto(F'+h,(F\cup\{f\})\setminus\{h\})$（$h$ 取 $F$ 的 $v$–$w$ 路）在门内大量失效并伴像碰撞：$K_4$ 深对 $1152$ 中失效 $1080$、$W_5$ $390400$ 中 $348230$、$K_{3,3}$ $167616$ 中 $147528$、随机 $n=5,6$ 十对图合计约 $1.1\times10^7$ 深对中约 $9.7\times10^6$。故深-深情形需多步或全局交换，“最小改动”单边方案出局。

状态：(1)(2) `PROVED`（含门）；深-深情形 `OPEN`；MTP `CONJECTURAL`；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''


def main():
    os.makedirs('logs/backups', exist_ok=True)
    shutil.copy2(DOC, BAK)
    t = io.open(DOC, 'r', encoding='utf-8', newline='').read()
    assert '\r' not in t
    old_L = t.count('\n') + 1
    old_B = len(t.encode('utf-8'))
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
    assert lines[6].startswith('最新 R = R2012-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2012-A', '最新 R = R2013-A')
    ins_old = '纸面口收窄为“$u\\sim v$ 与 $v\\sim w$ 同时在 $F$ 中”的深情形；'
    assert frontier.count(ins_old) == 1, 'anchor frontier missing'
    ins_new = ins_old + '三顶点多重图闭式 $\\Delta=R+R^2$ 与深情形分解（R2013-A）；'
    frontier = frontier.replace(ins_old, ins_new)
    stats_old = '文档统计：2685 行 / 668386 B。'
    assert frontier.count(stats_old) == 1
    frontier = frontier.replace(stats_old, '文档统计：@@L@@ 行 / @@B@@ B。')
    t = t.replace(old_frontier, frontier)
    L = t.count('\n') + 1
    B = len(t.encode('utf-8'))
    tt = t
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
    assert t.count('R2013-A') >= 2
    io.open(DOC, 'w', encoding='utf-8', newline='\n').write(t)
    print('lines %d -> %d delta %d' % (old_L, L, L - old_L))
    print('bytes %d -> %d delta %d' % (old_B, B, B - old_B))
    print('rblock lines', bl, 'bytes', bb, 'count', t.count('R2013-A'))


if __name__ == '__main__':
    main()
