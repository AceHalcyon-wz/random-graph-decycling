import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2040.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2040-A（$T$ 的边消去恒等式、归约到"三臂基类"、D-331 的成因勘误）.**
(i) 恒等式（`PROVED`）：设边 $g$ 不与 $u,v,w$ 任何一点相接。每个森林或避开或含 $g$，且 $g$-收缩保持 $\{u,v,w\}$ 的分拆，故逐类有 $Z_\pi(H)(x)=Z_\pi(H-g)(x)+x_g\,Z_\pi(H/g)(x')$（$x'$ 为 $E\setminus\{g\}$ 的权）。$T$ 对五点计数是二次型，于是
$$T(H)=T(H-g)+x_g^{2}\,T(H/g)+x_g\,\mathrm{CROSS}_0,$$
$$\mathrm{CROSS}_0=A_1B_2+A_2B_1+C_1D_2+C_2D_1-E_1F_2-E_2F_1,$$
其中 $A=Z_{uv}$、$B=Z_{vw}$、$C=Z_{uw}$、$D=Z-Z_5$、$E=Z_5$、$F=Z_1$，下标 $1,2$ 分别指 $H-g$、$H/g$。门 $22/22$ 逐单项相等（$n=5$–$7$、$m=4$–$8$）。
(ii) D-331 的成因（勘误）：R2039-A 报的"逐类可加性失败"不是数学事实，而是 (i) 的恒等式漏掉了 $x_g$ 因子（$H/g$ 侧应带 $x_g^2$、混合项带 $x_g$；在 $x_g=1$ 处两者重合，故"总可加"在权重 $1$ 处成立）；D-331 应读作"实现漏因子"，不是"归约失效"。
(iii) 归约（`PROVED` 条件链）：由 (i)，$T(H)\succeq0$ 由 $T(H-g)\succeq0$、$T(H/g)\succeq0$ 与 $\mathrm{CROSS}_0\succeq0$ 推出。沿所有不与 $\{u,v,w\}$ 相接的边反复迭代，即归约到基类
$$\mathcal B=\{H:\ \text{每条边都与 }\{u,v,w\}\text{ 中某点相接，且 }uv,vw\notin E(H)\}$$
（即 $H$ 是"三臂星"结构的子图，外加可能的一条 $uw$），再加上每一步的 $\mathrm{CROSS}_0\succeq0$。
(iv) XB 门（`COMPUTATIONALLY_VERIFIED`）：$\mathrm{CROSS}_0\succeq0$ 在 $22$ 例全部成立（最小系数 $0$–$2$），与 R2038-A 同批两次独立读数（$24/24$、$14/14$）同向。
状态：(i)(iii) `PROVED`（含门）；(ii) 勘误；(iv) 门；$T$ 的纸面口 = 基类 $\mathcal B$ 上的 $T\succeq0$ 与 XB；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2039-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2039-A', '最新 R = R2040-A')
    ins_old = '与边消去工程警报 D-331（R2039-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '边消去恒等式 $T(H)=T(H-g)+x_g^2T(H/g)+x_g\\mathrm{CROSS}_0$ 与归约到"三臂基类"（XB 门 $22/22$；D-331 成因勘误为漏 $x_g$ 因子；R2040-A）；')
    stats_old = '文档统计：2999 行 / 718213 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2040-A'))


if __name__ == '__main__':
    main()
