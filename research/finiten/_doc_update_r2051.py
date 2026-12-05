import io, shutil, os

DOC = '随机图去环数.md'
BAK = 'logs/backups/decycling_2026-10-31_pre_r2051.md'
ANCHOR6 = '## 6 严格下界机器'

RBLOCK = r'''**R2051-A（"$uvw$-叶的 $v$-臂自由"判否 D-337：机理是 $v$ 与侧翼叶相接）.**
(i) 判否（D-337）：若把每个 $uvw$-叶的 $v$-臂看成"自由选择"（对每个森林独立地乘一个 $(1+t_v)$），则应有两图间的缩放恒等式 $T(H_{uvw})= (1+t_v)^{2}T(H_{uw})$（$T$ 对五点计数二次）。反例：$H_{uvw}=uv{+}vw{+}uvw{+}uw$ 与 $H_{uw}=uv{+}vw{+}uw{+}uw$（各 $9$ 与 $8$ 条边），实测 $T(H_{uvw})$ 有 $2520$ 项，而 $(1+t_v)^{2}T(H_{uw})$ 有 $5508$ 项，二者不等。
(ii) 机理：基类中 $v$ 与两侧翼叶相接（每个 $uv$-叶连 $v$、每个 $vw$-叶连 $v$），故 $uvw$-叶的 $v$-臂与侧翼路径可以合成环，$v$-臂不是自由的。这正是混合情形的 $\Phi$ 取 $70$/$90$/$1059$ 项（而非"缩放后的 $51$ 项"）的来源，也是 D-335（混合 $\Phi$ 不可约）的机理。
(iii) 归约账不变：$T\succeq0$ 的剩余仍为"混合 $uvw$ 的 $\Phi\succeq0$"与 XB；已证四类 $uw$-侧保持不变。
状态：(i)(ii) 判否与机理（含显式项数对比）；(iii) 账；MTP 仍 `CONJECTURAL`，主靶不变。(@@DL@@ 行，@@DB@@ B)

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
    assert lines[6].startswith('最新 R = R2050-A'), lines[6][:40]
    old_frontier = lines[6]
    assert t.count(ANCHOR6) == 1
    t = t.replace(ANCHOR6, blk + ANCHOR6)
    frontier = old_frontier.replace('最新 R = R2050-A', '最新 R = R2051-A')
    ins_old = '"$BZ$ 减非负修正"判否 D-336（R2050-A）；'
    assert frontier.count(ins_old) == 1
    frontier = frontier.replace(ins_old, ins_old + '$uvw$-叶 $v$-臂自由判否 D-337（R2051-A）；')
    stats_old = '文档统计：3113 行 / 738914 B。'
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
    print('checks', t.count('@@'), t.count('|'), t.count('$$') % 2, t.count('R2051-A'))


if __name__ == '__main__':
    main()
