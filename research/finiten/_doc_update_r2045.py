import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2045.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2045-A（$\Phi$ 与侧翼叶数无关；单/双 $uw$-叶与 $uw$ 边长度的显式形态）.**
(i) 不变性（`COMPUTATIONALLY_VERIFIED`）：固定 $uw$-侧数据、改变 $uv$-叶数（$1,2,3$）或 $vw$-叶数（$1,2$），商 $\Phi$ 逐项相同——$(uv){+}uw{+}vw$、$(2uv){+}uw{+}vw$、$(3uv){+}uw{+}vw$ 三例都给出 $\Phi=z_uz_w(1+z_u)(1+z_w)$，$(uv){+}uw{+}(2vw)$ 亦同。故 $\Phi$ 只是 $uw$-侧数据的函数；侧翼叶只贡献完全平方因子。
(ii) 单 $uw$-叶闭式（`PROVED`+门）：设该叶两边的权为 $z_u,z_w$，$A=1+z_u+z_w$、$B=z_uz_w$，则
$$\Phi=B\,(A+B)=z_uz_w\,(1+z_u)(1+z_w).$$
(iii) 双 $uw$-叶（`COMPUTATIONALLY_VERIFIED`）：$\Phi=F_1F_2$，其中 $F_1=z_2z_3+z_4z_5+z_2z_3z_4+z_2z_3z_5+z_2z_4z_5+z_3z_4z_5$ 是"至少一个 $uw$-叶全用"的权和**去掉两叶全用的 $B_1B_2$**（四点环 $u x w y u$ 的修正），$F_2$ 为 $13$ 项非负多项式；两者系数全非负。
(iv) 带 $uw$ 边（$uv{+}uw{+}vw$ 再加一条 $uw$ 边，$z_6$）：$\Phi=[z_2z_3+z_2z_6+z_3z_6+z_6]\cdot[(1+z_2)(1+z_3)(1+z_6)-z_2z_3z_6]$，两因子非负（第二个是"三角形 $u w x$ 的环修正"）。
(v) 读法：基类剩余靶 $\Phi\succeq0$ 现是**两终端（$u,w$）**问题——原问题在少一个终端时的影子；结合 (ii)–(iv) 的形态（"连接权和 × 环修正后的总权"），$\Phi$ 可望用同一套"平方因子加余项"机制递归处理。
状态：(i) 门；(ii)–(iv) 闭式与门；(v) 读法；基类靶 $=\Phi\succeq0$；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2044-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2044-A', '最新 R = R2045-A')
    ins_old = '$\\Phi$ 只含 $uw$-侧；R2044-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$\\Phi$ 与侧翼叶数无关及其单/双 $uw$-叶闭式（R2045-A）；')
    stats_old = '文档统计：3056 行 / 728569 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2045-A'))


if __name__ == '__main__':
    main()
