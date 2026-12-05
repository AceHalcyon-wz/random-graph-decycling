import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2057.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2057-A（$\Phi$ 对 $uvw$-叶 $v$-臂的单调性：混合情形缩为一条单调性引理）.**
(i) 单调性（`COMPUTATIONALLY_VERIFIED`，$5$ 处核对）：基类中含 $uvw$-叶的实例上，$\Phi$ 关于每个 $uvw$-叶的 $v$-臂边权**系数级单调不减**——$uvw{+}uw$ 上 $\Phi(H)-\Phi(H-v)$ 有 $19$ 项、零负；$2uvw$ 上分别删两臂各得 $20$ 项、零负（同时删两臂 $39$ 项、零负）；$uvw{+}\varepsilon$ 上 $1$ 项、非负。
(ii) 归约（`PROVED` 条件链）：删去全部 $v$-臂后 $uvw$-叶退化为 $uw$-叶，该族已由 R2047-A（$\Phi=B_{uw}Z_{uw}$）与 R2048-A 关闭。故
$$\big[\Phi\succeq0\ \text{于混合情形}\big]\ \Longleftarrow\ \big[\text{$v$-臂单调性}\big]\ +\ \big[\Phi\succeq0\ \text{于 }uw\text{-叶族}\big],$$
后者已证；于是基类纸面口只剩**一条单调性引理**。
(iii) 与 XB 的关系：$T\succeq0$ 的基类部分只差本条；整体另需 XB（R2052-A 已把"$g$ 不同块"归约到 $T(H_1)\succeq0$，同块仍开）。
状态：(i) 门；(ii) 条件归约；(iii) 账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

'''

REVIEW = r'''**R2057-A 弧审稿结论（基类 $\Phi$ 的单调性归约）.**
档次：把混合 $uvw$ 的 $\Phi\succeq0$ 归约为一条**关于单条边权（$v$-臂）的系数级单调性**，这是本题首次把基类剩余压到"一元单调"级别；若该引理获证，基类闭合，配合 XB 即 $T\succeq0$ 全图成立。
硬伤清单：(1) 单调性只在 $5$ 处核对，未证；(2) 只检了 $v$-臂，$uw$-叶与 $\varepsilon$ 边未检；(3) 同块 XB 仍开。
升档路径：(a) 证 $\partial_{t_v}\Phi\succeq0$（逐系数），则单调性立得；(b) 用删除—收缩恒等式把该导数写成显式非负和；(c) 在 $uw$-叶族上先证导数形态再归纳。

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
    assert lines[6].startswith('最新 R = R2056-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    pos = t.find('\n## 12 ')
    assert pos > 0 and t.count('\n## 12 ') == 1
    t = t[:pos + 1] + REVIEW + t[pos + 1:]
    frontier = old_frontier.replace('最新 R = R2056-A', '最新 R = R2057-A')
    ins_old = '度二闭式误用判否 D-338（R2056-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\Phi$ 对 $v$-臂单调性（混合情形缩为一条单调性引理；R2057-A）；')
    stats_old = '文档统计：3157 行 / 746192 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2057-A'))


if __name__ == '__main__':
    main()
