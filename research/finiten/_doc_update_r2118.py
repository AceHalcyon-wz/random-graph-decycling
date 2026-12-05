import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2118.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2118-A（简化靶的规范对偶搬移：零碰撞但覆盖约四分之一；两类失配的精确刻画）.**

(i) 规范移动（定义）：坏对 $(F,G)$（$F$ 全分离，$G$ 全连通或 $v\sim w$）取 $G$ 中唯一 $v$--$w$ 路 $P$，映射为 $(F\cup P,\ G\setminus P)$。

(ii) 有效性（`PROVED`）：若 $P\cap F=\emptyset$、$F\cup P$ 无圈且 $P$ 的内部不进入 $F$ 中 $u$ 的分量，则像对同桶，$F\cup P$ 的类为 $vw$（$u$ 仍分离），$G\setminus P$ 满足 $v\nsim w$（森林中 $v$--$w$ 路唯一），故像对落在 $\mathrm{GOOD}''$ 内。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：在 $C_5$--$C_7$、$K_{3,3}$ 全部定义域三元组上，凡规范移动有效的坏对（$21+396+4\,116+4\,608=9\,141$ 例）**零碰撞**，即规范移动在定义域上是单射。

(iv) 覆盖与失配（`COMPUTATIONALLY_VERIFIED`）：有效比例 $23\%$（$C_5$）、$24\%$（$C_6$）、$24\%$（$C_7$）、$21\%$（$K_{3,3}$）；其余分两类——"遮挡"（$P\cap F\ne\emptyset$，占 $60/90$、$1\,172/1\,644$、$12\,538/17\,080$、$11\,520/21\,504$）与"坏像"（$P$ 把 $u$ 并进 $v$--$w$ 分量）。故单移动不够，但两类失配的描述是精确的。

(v) 结论：简化靶的纸面证明只差两条修复规则——遮挡情形改用"$P$ 减去 $F$ 的重叠段"或换用另一条 $v$--$w$ 路；坏像情形改用 $u$--$v$ 或 $u$--$w$ 路。两条修复的规范性与单射性是唯一剩余纸面口；桶级匹配（R2117-A）已由完整 $v_3$ 族保证。

(vi) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；本块给出规范单射的"零碰撞"证据与失配分类。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2117-A')
L7 = L7.replace('最新 R = R2117-A', '最新 R = R2118-A', 1)
clause = ('；规范对偶搬移零碰撞（9 141 例）但覆盖仅约四分之一，两类失配已精确刻画（R2118-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2118-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7; t = '\n'.join(lines)
blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n'); nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk: break
    blk = newblk
t = t.replace(A6, blk + A6, 1)
TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB): t = tt; break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'): t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
