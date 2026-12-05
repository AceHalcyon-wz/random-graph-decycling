import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2052.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2052-A（$1$-和的 XB 恒等式：$g$ 不在三点所在块时 $\mathrm{CROSS}_0$ 完全化为 $T(H_1)$ 的倍数）.**
(i) 定理（`PROVED`+门）：设 $H=H_1\cup H_2$ 在割点 $c$ 相接（$H_1\cap H_2=\{c\}$），三点 $u,v,w\in V(H_1)$，$g\in E(H_2)$。则
$$\mathrm{CROSS}_0(H,g)=2\,Z(H_2-g)\,Z(H_2/g)\,T(H_1).$$
证明：三点全在 $H_1$ 且 $H_1\cap H_2=\{c\}$，故 $Z_\pi(H)=Z_\pi(H_1)Z(H_2)$、$Z_\pi(H-g)=Z_\pi(H_1)Z(H_2-g)$、$Z_\pi(H/g)=Z_\pi(H_1)Z(H_2/g)$；代入六项 $\mathrm{CROSS}_0$ 并按 $H_1$-因子合并，即得 $2Z(H_2-g)Z(H_2/g)\big[Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1\big]_{H_1}$。
门：四例（三角与三角、三角与路、$C_4$ 与三角、$C_4$ 加悬挂与三角）逐项相等，项数 $48,18,32,96$（统一全局标号下重建的实现；此前 R2051 前的旧实现因 $H_2$ 顶点标号错位误报，已弃用）。
(ii) 推论：该构形下 XB $\iff T(H_1)\succeq0$（因子 $2Z(H_2-g)Z(H_2/g)\succeq0$ 自动）。故 XB 的实质内容只在"$g$ 与三点同块（或 $H$ 的 $2$-连通核）"时出现——与 R1984-A 的割点分解同型。
(iii) 归约账：两纸面口缩为"$2$-连通（或 $g$ 与三点同块）的 XB"与"混合 $uvw$ 的 $\Phi\succeq0$"；基类四类已证不变。
状态：(i) 定理（含门）；(ii)(iii) 推论与归约账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2051-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2051-A', '最新 R = R2052-A')
    ins_old = '$uvw$-叶 $v$-臂自由判否 D-337（R2051-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$1$-和 XB 恒等式 $\\mathrm{CROSS}_0=2Z(H_2-g)Z(H_2/g)T(H_1)$（R2052-A）；')
    stats_old = '文档统计：3119 行 / 740094 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2052-A'))


if __name__ == '__main__':
    main()
