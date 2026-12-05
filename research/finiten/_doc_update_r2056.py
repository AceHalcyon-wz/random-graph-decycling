import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2056.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2056-A（"把度二闭式用到 $uw$-叶"判否 D-338：对必须是度二点的两条关联边）.**
(i) 判否（D-338）：文档 R2015-A 的度二闭式 $\Delta_{ef}(G)=Z_{G-x}R^{uw}_{G-x}$ 的前提是**对 $(e,f)$ 恰为度二点 $x$ 的两条关联边**（串联情形）。若把 $x$ 取成基类中的 $uw$-叶（其邻居为 $u,w$）而对仍取 $(uv,vw)$，恒等式不成立：五个实例（$uv{+}uw{+}vw$、$uv{+}uw{+}vw{+}uvw$、$uv{+}2uw{+}vw$、$uv{+}uw{+}vw$ 加 $uw$ 边、$2uv{+}uw{+}vw{+}uvw$）上 $T(H)$ 与 $Z_{(H+uv+vw)-x}R^{uw}_{(H+uv+vw)-x}$ 的项数依次为 $144$ 对 $81$、$2520$ 对 $1918$、$1836$ 对 $722$、$144$ 对 $81$、$15120$ 对 $15400$，逐项不等。
(ii) 读法：度二闭式的前提在三点连接形中不可省——$uw$-叶提供的是"连接 $u,w$ 的中间点"，不是"对的两个端点"；R2044-A 的平方因子定理才是侧翼叶在三点形中的正确作用方式。
(iii) 归约账不变：混合 $uvw$ 的 $\Phi\succeq0$ 与同块 XB 仍开；基类四类与 $1$-和归约保持。
状态：(i)(ii) 判否与读法；(iii) 账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2055-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2055-A', '最新 R = R2056-A')
    ins_old = '$K_{3,3}$ 上 XB 符号权核验（$534$ 项零负；R2055-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '度二闭式误用判否 D-338（R2056-A）；')
    stats_old = '文档统计：3151 行 / 744989 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2056-A'))


if __name__ == '__main__':
    main()
