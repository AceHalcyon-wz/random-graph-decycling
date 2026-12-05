import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2072.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK_HEAD = r"""**R2072-A（$T\succeq0$ 门扩到 $n=8$--$9$ 稠密与 $3$-连通档：$22$ 例、$1\,222\,549$ 单项、零负）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，`tgate_2072.py`，确定性种子）：按边重集计数的符号扫描（正类 $ab,ac,bc,n_1c$ 与负类 $n_1e$ 的差）在 $22$ 例上零负——随机 $n=7$（$m=10,11$）、$n=8$（$m=10$--$13$）、$n=9$（$m=11,12$）各两例，单项数 $5436$--$102\,165$；$3$-连通随机例（$n=7,m=12$；$n=8,m=12,13$ 各两例；$n=9,m=12$）单项数 $28\,660$--$184\,190$。合计 $1\,222\,549$ 单项、负系数 $0$。

(ii) 与既有门的关系：$n\le6$ 由 MTP 穷举覆盖（R1894-A/R1895-A），$n=7$ 稀疏档由 R1964-A/R2029-A 覆盖；本条补上 $n=8$--$9$ 稠密档与 $3$-连通核。三者合起来使 $T\succeq0$ 在“穷举 $n\le6$ 加随机 $n=7$--$9$（含 $3$-连通）”上无例外。

(iii) 结构观察：多数单项系数恰为 $0$（例如一例 $184\,190$ 单项中零系数约半），故 $T$ 的支撑远小于全部边重集；与“森林上 $T\equiv0$”（R2039-A）同向，说明 $T$ 只由带环的联合结构贡献。此观察支持把 $T$ 读作“环空间上的和”，但本条不给出证明。

(iv) 口径：本条只做 $\{e,f\}$ 外全部边权的系数扫描（MTP 的全变量口径），权重取 $1$（单项计数）；不含 $t$ 的数值代入，也不涉及解析单调性。

状态：(i) 门；(ii) 与既有门的关系；(iii) 结构观察；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2071-A')
L7 = L7.replace('最新 R = R2071-A', '最新 R = R2072-A', 1)
clause = chr(65307) + '$T' + chr(92) + r'succeq0$ 门扩到 $n=8$--$9$（$m\le13$，含 $6$ 个 $3$-连通例；' + \
         r'$22$ 例 $1\,222\,549$ 单项零负；R2072-A）'
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2072-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause[1:] + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

blk = BLOCK_HEAD.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK_HEAD.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk:
        break
    blk = newblk

t = t.replace(A6, blk + A6, 1)
TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB):
        t = tt
        break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
