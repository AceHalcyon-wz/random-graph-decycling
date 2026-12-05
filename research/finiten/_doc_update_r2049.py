import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2049.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2049-A（混合 $uvw$ 情形的 $\Phi$ 普查：系数全非负但不可约（D-335），乘积机制不可外推）.**
(i) 普查（`COMPUTATIONALLY_VERIFIED`，精确整除）：六个混合实例上 $\Phi$ 的项数与负系数为——$uvw{+}uw$：$70$ 项、零负；$2uvw$：$90$ 项、零负；$2uvw{+}uw$：$1059$ 项、零负；$uvw{+}2uw$：$726$ 项、零负；$2uvw{+}\varepsilon$：$350$ 项、零负；$uvw{+}uw{+}\varepsilon$：$228$ 项、零负。
(ii) 判否（D-335）：这六个 $\Phi$ 在 $\mathbb Z[z]$ 上**不可约**（`factor_list` 只返回一个因子、常数项为 $1$）。因此 R2047-A/R2048-A 的"$\Phi=B_{uw}Z_{uw}$（乘积形态）"机制不能外推到混合情形；混合 $\Phi$ 的正性必然是**和级**（平方和型）现象，而不是任何因式分解。
(iii) 归约账更新：基类 $T\succeq0$ 的已证范围保持为"纯 $uw$-叶族、单 $uvw$-叶、$uw$-叶加 $uw$ 边"三类；剩余 $=$ 混合 $uvw$ 的 $\Phi\succeq0$（不可约、系数全非负、项数 $70$–$1059$）加上 XB。
(iv) 方法学：这与文档早前"正性为纯总量相消"（D-1346 系）及主靶"平方和形态"一致——基类上必须走 SoS/对合路线，不能靠因式分类（D-310 同型教训）。
状态：(i) 门；(ii) 判否；(iii) 归约账；(iv) 读法；混合 $\Phi\succeq0$ 与 XB 仍为纸面口；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2048-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2048-A', '最新 R = R2049-A')
    ins_old = '（混合 $uvw$ 判否 D-334；R2048-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '混合 $uvw$ 的 $\\Phi$ 普查：系数全非负但不可约（D-335；R2049-A）；')
    stats_old = '文档统计：3094 行 / 735294 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2049-A'))


if __name__ == '__main__':
    main()
