import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-30_pre_r1987.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R1987-A（R1981/R1984/R1985 的独立引擎复核：三条承重恒等式在 `delta_poly` 上零失配）.**

方法：把本弧三条承重恒等式全部改在权威引擎（`type_engine.delta_poly` 加 `cone_edges_phi_verify.contract_full` 的像标号）上重算——与 R1981/R1984/R1985 所用的“收缩式 $\Delta=Z_{Y/e}Z_{Y/f}-Z_YZ_{Y/ef}$ 加自建并查集标号”是不同代码路径。
① $\Phi$ 的纯-$H$ 括号（R1981-A）：引擎 $\Phi=(\Delta(H)-\Delta(H-g)+t^2\Delta(H/g))/t$ 与 $Z_{H/e}Z_{H/fg}+Z_{H/f}Z_{H/eg}-Z_{H/g}Z_{H/ef}-Z_HZ_{H/efg}$ 在随机 $n=5$–$8$、$m\le n+5$、非退化 $g$ 上 $177/177$ 逐位相等。
② 割点跨块分解（R1984-A）：$\Phi(H,g)=2Z(H_2)Z_{H_2/g}\Delta_{ef}(H_1)$ 在随机割点图（$e,f$ 一侧、$g$ 另一侧）上 $144/144$ 逐位相等。
③ 圈上 $\Delta$（R1985-A）：$\Delta_{ef}(C_\ell)=[t(1+t)]^{\ell-2}$ 在引擎上 $\ell=3$–$10$ 全部 $8/8$ 精确。

结论：三条恒等式已双引擎（自建收缩式 $+$ 权威 `delta_poly`）交叉验证，排除了 R1977-A 那类共享约定错误（同 D-312 的风险）；本弧唯一未闭合的约定缺口仍是 `phi_convention.five_term`（D-313），其门须以 `contract_full` 标号复跑或以 R1981-A 的纯-$H$ 括号替代。

状态：审计（无新数学命题，仅交叉验证）。主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R1986-A')
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R1986-A', '最新 R = R1987-A')
    ins_old = 'R1986-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + 'R1981/R1984/R1985 三承重恒等式的独立引擎复核（$177/177$、$144/144$、$8/8$，R1987-A）；')
    stats_old = '文档统计：2367 行 / 612009 B。'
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
    print('counts R1987-A', t.count('R1987-A'))


if __name__ == '__main__':
    main()
