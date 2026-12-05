import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2067.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2067-A（三条承重恒等式的回归套件：$(1)(2)$ 全过；$(3)$ 在"$g$ 触 $u$ 或 $w$"处报异，域限制待判）.**
(i) 回归（`regress_2067.py`）：在 $K_4$、$C_6$、$K_{3,3}$ 上——(1) 四分解 $\Delta=b_eb_f-ac$ 三例全过；(2) 分拆恒等式 $T=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$ 三例全过；(3) 边消去恒等式 $T(H)=T(H-e)+t_e^2T(H/e)+t_e\mathrm{CROSS}_0$：$K_4$（$g$ 为 $v$-臂型）过，$C_6$（三点 $(0,2,4)$、$g=(5,0)$ 触 $u$）与 $K_{3,3}$（三点 $(0,1,3)$、$g=(2,3)$ 触 $w$）**不过**。
(ii) 影响与口径：$(3)$ 的失效**不影响**已记录的 $T\succeq0$ 与单调性门（二者都由直接计算核验，见 R2061-A/R2064-A）；但它意味着"$\mathrm{XB}\iff$ 超可加"的等价（R2060-A/R2061-A）在"$g$ 触 $u$ 或 $w$"的边上**需要重新核验**。候选解释有二：实现错位（规则十九/二十），或这些边上的恒等式本身需要额外修正项。
(iii) 待办（下轮首动作）：用统一全局标号的最小算例（$C_4$ 三点 $(0,1,2)$、$g=(3,0)$）逐项对比两侧，判定是实现问题还是域限制；若为域限制，则把 R2060-A 的等价与 R2059-A 的臂型恒等式一并收紧到"$v$-臂型"。
状态：(i) 回归读数；(ii)(iii) 影响与待办；主靶与纸面口不变（同块单调性）；MTP 仍 `CONJECTURAL`。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2065-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2062-A', '最新 R = R2062-A')
    ins_old = '$\\mathrm{CROSS}_0\\succeq0\\iff T(H)\\succeq T(H-e)+t_e^2T(H/e)$（R2060-A）；'
    pass  # skip clause insert
    frontier = frontier.replace(ins_old, ins_old + '唯一纸面口终形 $\\partial_{t_e}T\\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A）；')
    stats_old = '文档统计：3236 行 / 759179 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2067-A'))


if __name__ == '__main__':
    main()
