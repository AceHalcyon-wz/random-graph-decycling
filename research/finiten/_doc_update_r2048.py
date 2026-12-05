import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2048.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2048-A（$\Phi=B_{uw}Z_{uw}$ 再添两个闭合情形；混合 $uvw$ 情形判否 D-334）.**
(i) 新增闭合情形（`PROVED`（族内）+门）：$uw$-侧为一个 $uw$-叶**加一条 $uw$ 边**时
$$\Phi=B_{uw}\,Z_{uw}\ \succeq\ 0\qquad(\text{两侧各 }18\text{ 项，逐项相等}),$$
即 R2045-A(iv) 的两个因子恰是"连接权 $\times$ 总权"。加上 R2047-A 的"纯 $uw$-叶族（任意 $k$）"，$B_{uw}Z_{uw}$ 机制已覆盖两类无穷族。
(ii) 单 $uvw$-叶（`PROVED`（该例）+门）：$\Phi\,(1+t_v)^{2}=B_{uw}Z_{uw}$（$v$-臂边权为 $t_v$）；即 $uvw$-叶的 $v$-臂以 $(1+t_v)^{2}$ 的形式只影响"被除掉的幂"，而不改变 $\Phi$ 的形态。
(iii) 判否（D-334）：上述"$\Phi\cdot\prod_{uvw}(1+t_v)^2=B_{uw}Z_{uw}$"不能外推到混合情形——两个 $uvw$-叶（$\Phi$ 有 $90$ 项，而 $B_{uw}Z_{uw}$ 有 $429$ 项）、$uvw$-叶加 $uw$ 边（$27$ 对 $54$）、$uvw$-叶加 $uw$-叶（$70$ 对 $153$），三者逐项不等。故 $uvw$-叶之间的相互作用（它们共享 $v$）引入了 $B_{uw}Z_{uw}$ 之外的修正。
(iv) 基类现状（累计）：$T\succeq0$ 已证于——任意侧翼叶数下的三类 $uw$-侧：(a) 纯 $uw$-叶（任意条），(b) 恰一个 $uvw$-叶，(c) 一个 $uw$-叶加 $uw$ 边；未证于——含 $uvw$-叶的混合与多 $uvw$ 情形（$\Phi$ 分别有 $27$、$70$、$90$ 项且系数全非负）。
状态：(i)(ii) 族内定理（含门）；(iii) 判否；(iv) 归约账；$uvw$ 混合 $\Phi\succeq0$ 与 XB 仍是两个纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2047-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2047-A', '最新 R = R2048-A')
    ins_old = '纯 $uw$-叶族闭合 $\\Phi=B_{uw}Z_{uw}$（$uvw$-叶不可约化 D-333；R2047-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$uw$-叶加 $uw$ 边与单 $uvw$-叶亦闭合（混合 $uvw$ 判否 D-334；R2048-A）；')
    stats_old = '文档统计：3085 行 / 733606 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2048-A'))


if __name__ == '__main__':
    main()
