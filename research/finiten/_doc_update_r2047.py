import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2047.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2047-A（$\Phi=B_{uw}Z_{uw}$ 对"纯 $uw$-叶"侧成立：该子族闭合；$uvw$-叶不可约化 D-333）.**
(i) 定理（族内，`PROVED`+门）：若 $uw$-侧只由 $k$ 个 $uw$-叶组成（$u$、$w$ 各与每叶连一条边，即 $k$ 条长 $2$ 的平行路），记该子图的森林总权为 $Z_{uw}$、连接 $u,w$ 的森林权为 $B_{uw}$，则
$$\Phi=B_{uw}\,Z_{uw}\ \succeq\ 0 .$$
门（独立子集引擎，已修正 R2047 初版里并查集分支失效的错误实现）：$k=1,2,3$ 时 $\Phi$ 与 $B_{uw}Z_{uw}$ 逐项相等，项数 $4,51,487$；$Z_{uw}$ 项数 $4,15,54$，$B_{uw}$ 项数 $1,6,27$。
(ii) 与 R2044-A 合并：基类中"$uw$-侧为纯 $uw$-叶"的整族（任意 $k$、任意侧翼叶数、任意权）满足
$$T=\Big[\prod_{uv\text{-叶}}(1+p+q)^{2}\Big]\Big[\prod_{vw\text{-叶}}(1+r+s)^{2}\Big]\,B_{uw}Z_{uw}\ \succeq\ 0 ,$$
故该族上 $T\succeq0$ 是定理（把 R2046-A 的单连接情形推广到任意多条平行 $uw$-路）。
(iii) 判否（D-333）：$uvw$-叶**不能**约化为 $uw$-叶。含一个 $uvw$-叶与一个 $uw$-叶时 $\Phi$ 有 $70$ 项，而"删去 $v$-边"后的纯 $uw$-叶侧（$k=2$）给出 $51$ 项的 $B_{uw}Z_{uw}$，两者不等；单 $uvw$-叶时二者巧合相等（$\Phi=z_uz_w(1+z_u)(1+z_w)$）。
(iv) 剩余：基类靶缩为"$uw$-侧含 $uvw$-叶或含 $uw$ 边"的 $\Phi\succeq0$——目前只剩 $27$（$uvw$+$uw$ 边）、$70$（$uw$-叶+$uvw$）、$90$（双 $uvw$）项三种小形态及其组合。
状态：(i)(ii) 族内定理（含门）；(iii) 判否；(iv) 归约账；剩余 $\Phi$ 三形态与 XB 仍是纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2046-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2046-A', '最新 R = R2047-A')
    ins_old = '基类单 $uw$-连接子族闭合 $\\Phi=z_uz_w(1+z_u)(1+z_w)$（R2046-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '纯 $uw$-叶族闭合 $\\Phi=B_{uw}Z_{uw}$（$uvw$-叶不可约化 D-333；R2047-A）；')
    stats_old = '文档统计：3074 行 / 731850 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2047-A'))


if __name__ == '__main__':
    main()
