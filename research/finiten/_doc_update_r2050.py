import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2050.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2050-A（"$BZ$ 减非负修正"路线判否 D-336；基类弧审稿结论入 $\S11.6$）.**
(i) 判否（D-336）：记 $\Pi_v=\prod_{uvw\text{-叶}}(1+t_v)^{2}$。三个混合实例上，修正项
$$C:=B_{uw}Z_{uw}-\Phi\,\Pi_v$$
的系数**有正有负**：$uvw{+}uw$ 时 $C$ 有 $49$ 项、$2uvw$ 时 $387$ 项、$uvw{+}\varepsilon$ 时 $23$ 项，均非全非负。故混合 $\Phi$ 不能写成"$B_{uw}Z_{uw}$ 减去非负修正"；与 R2047-A/R2048-A 中 $C\equiv0$ 的三类情形成对照。
(ii) 现状账：$T\succeq0$ 的已证范围 $=$ 边消去基底（R2040-A）$+$ 剥叶（R2041-A）$+$ 四类 $uw$-侧（纯 $uw$-叶族任意条、单 $uw$-连接、$uw$-叶加 $uw$ 边、单 $uvw$-叶）；剩余 $=$ 混合 $uvw$ 的 $\Phi\succeq0$（不可约、系数全非负、$70$–$1059$ 项）与 XB。
状态：(i) 判否；(ii) 归约账；审稿结论已写入 $\S11.6$；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2045–R2050 基类弧审稿结论（平方因子定理与其覆盖范围）.**
档次：把基类 $T\succeq0$ 分解为"两条侧翼的完全平方 $\times$ $uw$-侧余项 $\Phi$"，并在一批无穷族上把 $\Phi$ 写成连接权 $\times$ 总权（$B_{uw}Z_{uw}$）——这是本题首次得到"平方因子 + 可数余项"的形态；若混合 $\Phi\succeq0$ 与 XB 均证，则基类闭合、$T\succeq0$ 全图成立，经塌缩定理得 $(BL^+)/(BL)/(SUP)/(TP^{\partial})$ 全线，属目标闭合级。
硬伤清单：(1) 平方因子定理只在 $6+$ 例上精确核对，一般整除性未证；(2) 混合 $uvw$ 的 $\Phi$ 不可约（D-335），"因式分解"路线封闭；(3) "$B_{uw}Z_{uw}$ 减非负修正"被 D-336 判否；(4) XB 仍只有机检（$98$ 例）。
升档路径：(a) 给 $\Phi$ 的系数以组合解释——$\Phi$ 系数全为整数且非负，若能把它数成"$uw$-侧消去图上的配置对数"即得 $\Phi\succeq0$；(b) 用 $T$ 对两侧翼变量的"两两对称"结构证明 $\prod(1+p+q)^2\mid T$；(c) XB 走 $H$ 的块/2-和分解（$g$ 与三点最多落在三块）。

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
    assert lines[6].startswith('最新 R = R2049-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    pos = t.find('\n## 12 ')
    assert pos > 0 and t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    frontier = old_frontier.replace('最新 R = R2049-A', '最新 R = R2050-A')
    ins_old = '（D-335；R2049-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '"$BZ$ 减非负修正"判否 D-336（R2050-A）；')
    stats_old = '文档统计：3101 行 / 736801 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2050-A'))


if __name__ == '__main__':
    main()
