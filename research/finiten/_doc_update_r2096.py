import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2096.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2096-A（残余的最终刻画：$m=v$ 且两臂重分配皆成圈；$Q_3$ 上"需双元素搬移"的 $12$ 对恰是此形且共用同一 $G$）.**

(i) 结构事实（`PROVED`）：当 Steiner 中心 $m=v$ 时，$A_u$、$A_w$ 是从 $v$ 出发的两条臂。由唯一路论证：$\mathrm{cl}(G-A_u)=vw$、$\mathrm{cl}(G-A_w)=uv$；而 $F\cup A_u$ 把 $u$ 与 $m=v$ 接通（$F$ 中 $u,v$ 分离），故 $\mathrm{cl}(F\cup A_u)=uv$；同理 $\mathrm{cl}(F\cup A_w)=vw$。于是两个臂重分配的**类对恒为** $(uv,vw)$ 与 $(vw,uv)$——都在允许集。**唯一可能的阻碍是 $F\cup A_u$ 或 $F\cup A_w$ 有圈。**

(ii) 推论：合并 R2094-A（$m\neq v$ 时的分量级端边转移与 $v$-臂转移都有定义）与本条，覆盖残余精确等于
$$\big\{m=v\big\}\ \cap\ \big\{F\cup A_u\ \text{成圈}\big\}\ \cap\ \big\{F\cup A_w\ \text{成圈}\big\}.$$

(iii) 机检（`COMPUTATIONALLY_VERIFIED`）：$Q_3$ 上 R2095-A(ii) 里"需双元素集合搬移"的 $12$ 对全部满足 $m=v$，且它们共用同一个 $G$（$F$ 各异）。这验证了 (ii) 的精确性：残余不是"某类图的病态"，而是"中心恰为 $v$ 且两臂都成圈"的局部形态。

(iv) 读法：至此 $T\succeq0$ 的覆盖问题被压成一条纯结构命题——"若 $m=v$ 且 $F\cup A_u$、$F\cup A_w$ 都成圈，则存在其它合法移动"。这条命题的失效点已经很局部（$Q_3$ 上 $12/480\,480$），可以按"臂成圈的位置"继续分类。

状态：(i) 结构事实 `PROVED`；(ii) 推论；(iii) 门；(iv) 读法；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2095-A')
L7 = L7.replace('最新 R = R2095-A', '最新 R = R2096-A', 1)
clause = (chr(65307) + '残余最终刻画：$m=v$ 时两臂重分类对恒合法，唯一阻碍是有圈；故残余 $=\\{m=v\\}\\cap\\{$两臂皆成圈$\\}$'
          r'（$Q_3$ 仅 $12$ 对，共用同一 $G$；R2096-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2096-A' not in L7:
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
