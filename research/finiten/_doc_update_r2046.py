import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2046.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2046-A（基类"单 $uw$-连接"子族闭合：$\Phi=z_uz_w(1+z_u)(1+z_w)$，故该子族上 $T\succeq0$ 已成定理）.**
(i) 单 $uw$-连接定理（`PROVED`（对该子族）+显式闭式）：设基类 $H$ 的 $uw$-侧恰有一个连接元——一个 $uw$-叶，或一个 $uvw$-叶（均无 $uw$ 边）——并记该元连到 $u,w$ 的两条边权为 $z_u,z_w$。则
$$\Phi=z_uz_w\,(1+z_u)(1+z_w),\qquad
T=\Big[\prod_{uv\text{-叶}}(1+p+q)^{2}\Big]\Big[\prod_{vw\text{-叶}}(1+r+s)^{2}\Big]\,z_uz_w(1+z_u)(1+z_w)\ \succeq\ 0 .$$
门（$5$ 例，精确整除且商逐项相同）：$uv{+}uw{+}vw$、$2uv{+}uw{+}vw$、$3uv{+}uw{+}vw$、$uv{+}uw{+}2vw$（$uw$-叶型，商 $=z_2z_3(1+z_2)(1+z_3)$ 等）与 $uv{+}vw{+}uvw$（$uvw$-叶型，商 $=z_4z_6(1+z_4)(1+z_6)$——$v$-边权 $z_5$ 不出现）。故该子族（任意侧翼叶数、任意权）上 $T\succeq0$ 是定理，不再依赖基类门。
(ii) 多连接余项（`COMPUTATIONALLY_VERIFIED`）：$uw$-侧含两个及以上连接元时 $\Phi$ 变为多式——$2uvw$ 情形 $90$ 项、$uvw{+}uw$ 边 $27$ 项、$uw$-叶${+}uvw$-叶 $70$ 项、双 $uw$-叶为两因子乘积（R2045-A(iii)）；全部系数零负，但均无单项闭式。
(iii) 归约更新：基类靶 $\Phi\succeq0$ 现分为"单连接（已闭合）"与"多连接（$\Phi$ 多式，仍开）"；前者覆盖无穷多图与全权。
状态：(i) 子族定理（含门）；(ii) 门；(iii) 归约账；多连接 $\Phi\succeq0$ 与 XB 仍是两个纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2045-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2045-A', '最新 R = R2046-A')
    ins_old = '$\\Phi$ 与侧翼叶数无关及其单/双 $uw$-叶闭式（R2045-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '基类单 $uw$-连接子族闭合 $\\Phi=z_uz_w(1+z_u)(1+z_w)$（R2046-A）；')
    stats_old = '文档统计：3065 行 / 730216 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2046-A'))


if __name__ == '__main__':
    main()
