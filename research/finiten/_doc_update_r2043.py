import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2043.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2043-A（XB 的扩样本门、森林上 XB 取等、以及 $T$ 的"消去树"展开）.**
(i) XB 扩样本门（`COMPUTATIONALLY_VERIFIED`）：在 $38$ 个更稠实例（$n=6$–$8$、$m=9$–$13$、$uv,vw\notin E(H)$、$g$ 避开三点）上 $\mathrm{CROSS}_0$ 逐单项零负（最差系数 $1$），同时 $T$ 零负。累计 XB 读数 $22+24+14+38=98$ 例全零负。
(ii) 森林上 XB 取等（`PROVED`+核对）：若 $H$ 是森林，则 $H-g$ 与 $H/g$ 也是森林，故由 R2039-A 的取等族 $T(H)=T(H-g)=T(H/g)=0$；代入 R2040-A(i) 的恒等式得
$$\mathrm{CROSS}_0(H,g)\equiv 0 .$$
路径实例（$P_7$、三点 $(0,2,5)$、$g=(3,4)$）上四个多项式全为空集，逐项核对通过。故 XB 与 $T\succeq0$ 一样在森林背景上精确取等——两者都不是"带余量"的不等式。
(iii) 消去树展开（`PROVED`，R2040-A(i) 的迭代）：把 (i) 沿所有不与 $\{u,v,w\}$ 相接的边反复展开，得
$$T(H)=\sum_{\text{展开叶}}\Big(\prod_{g\in\text{路径}}x_g\Big)\,\mathrm{CROSS}_0\big(g;\,H_g\big)\;+\;\sum_{\text{基类叶}}x^{\text{单项}}\,T(H_{\rm base}),$$
其中每个"展开叶"是一步 $g$-消去的混合项、每个"基类叶"是基类 $\mathcal B$ 的实例。因 $x_g\succeq0$（单项）、各项系数为整数，故
$$T\succeq0\Longleftarrow \text{XB}\ \text{与}\ T\succeq0\ \text{于基类}\ \mathcal B .$$
(iv) 读法：$T$ 的正性全部由"回路级"的 $\mathrm{CROSS}_0$ 与基类 $T$ 生成，森林上二者同时取等——这与 R2039-A 的取等族、R2038-A 的四项判否一起，把目标钉成"回路诱导的正性"，任何证明都必须解释回路的贡献方式。
状态：(i) 门；(ii)(iii) `PROVED`（含核对）；XB 与基类 $T$ 仍是两个纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2042-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2042-A', '最新 R = R2043-A')
    ins_old = '跨 gadget 长路径反例 D-332；R2042-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + 'XB 扩样本门 $38$ 例（累计 $98$）、森林上 $\\mathrm{CROSS}_0\\equiv0$ 与消去树展开（R2043-A）；')
    stats_old = '文档统计：3030 行 / 723766 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2043-A'))


if __name__ == '__main__':
    main()
