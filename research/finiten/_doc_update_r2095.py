import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2095.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2095-A（情形 C 的解剖：残余仅 $2\%$--$7\%$，其中 $92\%$ 由"臂边单边转移"覆盖，其余为臂重分配与双元素搬移；无锁死）.**

(i) 普查（`COMPUTATIONALLY_VERIFIED`，`caseC.py`）：R2094-A(iv) 的情形 C（三条终端路上都没有 $C_a$--$C_b$ 型跨界边）的规模为：$W_4$ $29/1062$、$K_{3,3}$ $152/6624$、$Q_3$ $32\,098/480\,480$。

(ii) 覆盖方式（`COMPUTATIONALLY_VERIFIED`）：对情形 C 逐对尝试（a）单边转移、（b）四类臂重分配、（c）双元素集合搬移。$W_4$ 全部 $29$ 由单边转移；$K_{3,3}$ 为单边转移 $134$ 加臂 $18$；$Q_3$ 为单边转移 $29\,600$、臂 $2486$、双元素 $12$——**无锁死对**。

(iii) 单边转移的落点（`COMPUTATIONALLY_VERIFIED`，$Q_3$）：$29\,600$ 个有单边转移解的情形 C 对中，**全部**所搬之边同时落在某条臂上并落在对应终端路上——即"臂边转移"，而非任意边。

(iv) 分解读法：于是 $T\succeq0$ 的覆盖可写成四个已命名部件的并——(甲) 分量级端边转移（R2094-A，`PROVED`）；(乙) $v$-臂转移（R2069-A(iv) 的论证，`PROVED` 但需"与 $v$ 相邻的臂边不落在 $C_v$ 内"）；(丙) 臂重分配（R2069-A(iv)，条件为无圈性）；(丁) 双元素集合搬移（$Q_3$ 上仅 $12$ 例，`OPEN`）。当前唯一未获纸面论证的覆盖部件是 (丁)。

(v) 口径：三点互异、简单图、权重 $1$；臂取真 Steiner 中心；双元素搬移指一次搬 $2$ 条边。

状态：(i)(ii)(iii) 门；(iv) 分解；(v) 口径；$T\succeq0$ 仍 `CONJECTURAL`（覆盖残余 $=$ (丁)），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2094-A')
L7 = L7.replace('最新 R = R2094-A', '最新 R = R2095-A', 1)
clause = (chr(65307) + '情形 C 解剖：残余 $2\\%$--$7\\%$，其中 $92\\%$ 由"臂边单边转移"覆盖，其余为臂重分配与双元素搬移，无锁死；'
          r'覆盖分解为四部件，(丁) 双元素搬移为唯一未证部件（R2095-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2095-A' not in L7:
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
assert t.count(chr(9)) == 11
open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
