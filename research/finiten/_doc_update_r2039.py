import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2039.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2039-A（分拆形的取等族：森林背景上 $T\equiv0$；以及 R2034–R2039 弧审稿结论）.**
取等族（`COMPUTATIONALLY_VERIFIED`）：$T:=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$ 在下列实例上恒等于零：$P_6$ 上顺序三点 $(0,2,4)$、$(1,3,5)$ 与相邻三点 $(0,1,2)$；三点分处三个连通分量的 $3K_2$（即 $Z_5=Z_{uv}=Z_{vw}=0$ 的平凡族）；星 $K_{1,4}$ 上以中心为 $v$ 的三点 $(1,0,2)$。相反 $T\not\equiv0$ 的实例：星上三点全为叶 $(1,2,3)$（$12$ 单项）、$P_6$ 加弦的三点 $(1,2,5)$（$16$）、$C_6$ 的 $(0,2,4)$（$144$）与 $(0,1,2)$（$16$）、$\theta$ 图的 $(2,3,4)$（$90$）与 $(0,1,2)$（$72$）；全部实例零负。
读法：$T$ 在森林背景上恒零（与 R1846-A 的"树背景 $\Delta$ 为精确平方"同族），故任何证明都必须在树上**取等**——机制只能是保多重集的符号反转对合（精确对消），不能是带余量的不等式估计；这也解释了 R2038-A 的四个加强全部判否（它们都要求非零余量）。
边消去归约的工程警报（`D-331`）：按 $Z_\pi(H)=Z_\pi(H-g)+Z_\pi(H/g)$（$g$ 不与 $u,v,w$ 相接，分拆保持）应有 $T(H)=T(H-g)+T(H/g)+\mathrm{CROSS}$，其中 $\mathrm{CROSS}$ 为二次型 $ab+cd-ef$ 的极化项。但机检出现 **总可加 $Z(H)=Z(H-g)+Z(H/g)$ 与总式 $T$ 恒成立、而逐类可加性失败 $24/24$** 的系统性不一致，同时 $\mathrm{CROSS}\succeq0$ 在 $24/24$ 例成立。二者不能同为真，故该实现有误，边消去归约暂判 `UNVERIFIED`，不得用于证明链；修复属纯工程（先重建逐类可加性的最小核验）。
状态：取等族读数 `COMPUTATIONALLY_VERIFIED`；D-331 为工程警报；MTP 仍 `CONJECTURAL`；主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2034–R2039 弧审稿结论（三顶点连接形）.**
档次：把 MTP 从"边对 + 3-连通核"改写为"任意图任意三点的连接不等式"，并证出分拆恒等式 $\Delta_3=Z_{uv}Z_{vw}+Z_{uw}(Z-Z_5)-Z_5Z_1$，属目标形态级重构（若成立则 $(BL^+)/(BL)/(SUP)/(TP^{\partial})$ 全线由塌缩定理落地）。
硬伤清单：(1) 分拆形的四项加强全判否（D-327、D-329、D-330），说明必须用两项相消；(2) 单边迁移的单射性未建立（R2038-A(iv)）；(3) 边消去归约的机检自相矛盾（D-331），该归约暂不可用；(4) 取等族（R2039-A）使一切松弛型证明无效，证明必须是对合型精确对消。
升档路径：(a) 先修 D-331 的逐类可加性核验（纯工程），若 $\mathrm{CROSS}\succeq0$ 成立则归约到"每条边都触 $\{u,v,w\}$"的基类，而该基类的五点计数可显式写出；(b) 直接在取等族上构造保多重集的对合；(c) 利用 $uv,vw\notin E(H)$ 的星结构做条件化（$v$ 在 $H$ 中不与 $u,w$ 相邻）。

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
    assert lines[6].startswith('最新 R = R2038-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    pos = t.find('\n## 12 ')
    assert pos > 0 and t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    frontier = old_frontier.replace('最新 R = R2038-A', '最新 R = R2039-A')
    ins_old = '与单边迁移构造（单射性 OPEN；R2038-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '分拆形取等族（森林背景 $T\\equiv0$）与边消去工程警报 D-331（R2039-A）；')
    stats_old = '文档统计：2988 行 / 715288 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2039-A'))


if __name__ == '__main__':
    main()
