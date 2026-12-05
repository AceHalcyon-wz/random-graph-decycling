import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2108.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2108-A（移动族 v3：臂前缀截断；$Q_3$ 两定义域三元组逐桶 Hall 全过，$8$ 个退化残余对被 $8/8$ 修复）.**

(i) 移动族 v3：在 v2（对称差边双向单边搬移，加三臂的整臂/臂减 $F$/臂减 $G$ 双向搬移，加转置）上增加"臂前缀与后缀"族——沿每条臂分别从终端端起、从真中心端起取前 $k$ 条边（$k=1..$臂长）作搬移集，并与 $F$、$G$ 取差集后各搬一次，全部双方向加转置。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$Q_3$ 取 $(0,2,5)$ 在 v2 下已逐桶 Hall 零失败（$522\,240$ 坏对，$102\,713$ 桶，nomove $=0$）；$Q_3$ 取 $(0,2,4)$ 在 v2 下仅余 $8$ 坏对与 $8$ 失败桶（$480\,480$ 坏对，$90\,451$ 桶），这 $8$ 对全被 v3 覆盖（$8/8$）。$C_5$--$C_7$、$K_{3,3}$ 在 v2 与 v3 下均零失败。逐桶 Hall 成立即给出同桶单射证书，故这些三元组上 $T_{\rm c}\succeq0$ 成立。

(iii) 残余结构（`COMPUTATIONALLY_VERIFIED`）：全部残余对的真中心退化到终端：$C_5$ 取 $(0,2,4)$ 时 $m=v$、$K_{3,3}$ 取 $(0,1,2)$ 的残余对恒 $m=v$、$Q_3$ 取 $(0,2,4)$ 的 $8$ 对亦 $m=v$。此时 $v$-臂为空，只能用远端臂；而单边搬移与"整臂"搬移同时失效。

(iv) 前缀截断例证（`COMPUTATIONALLY_VERIFIED`）：$Q_3$、$(0,2,4)$、$F=\{1,3,4,6,9,10,11\}$、$G=\{0,7\}$（按边序）；$G$ 的分量为 $\{0,1\}$、$\{2\}$、$\{3\}$、$\{4,7\}$、$\{5\}$、$\{6\}$；$w$-臂为 $4-5-1-2$。搬移前缀 $\{(4,5),(5,1)\}$ 后 $F'$ 的类为 $uv$、$G'$ 的类为 $uw$（$\{4,7\}$ 与 $\{0,1\}$ 合流），格 $(uv,uw)\in\mathrm{GOOD}$；而整臂搬移给出类 $1$（三终端全合流），是失效原因。

(v) 未决（`OPEN`）：一般图的逐桶 Hall（桶内匹配的显式化；当前证书为增广路匹配）；$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`。

状态：(i) 规则集扩充；(ii)--(iv) 门与结构；(v) 未决。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2107-A')
L7 = L7.replace('最新 R = R2107-A', '最新 R = R2108-A', 1)
clause = ('；$Q_3$ 两定义域三元组逐桶 Hall 全过（$522\,240$ 与 $480\,480$ 坏对），残余 $8$ 对由臂前缀截断修复（R2108-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2108-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 六次改写')]
assert len(qlines) == 1, qlines
NEWQ = (r"（2026-11-01 七次改写：靶 $T_{\rm c}\succeq0$ 不变。修正移动族 v3 下，$C_5$--$C_7$、$K_{3,3}$、"
        r"$Q_3$ 两定义域三元组的逐桶 Hall 全过（R2107-A、R2108-A）；残余只出现在真中心落在终端的退化对，"
        r"由臂前缀截断覆盖。队列：① 一般图的逐桶 Hall 纸面化（把单边/整臂/前缀三类合成一条规范规则并证匹配满）；"
        r"② Petersen 与 $K_{4,4}$ 的定义域门；③ 若两轮内不闭合，按 §12.6 丙路径收束。）")
tl = t.split('\n')
tl[qlines[0]] = NEWQ
t = '\n'.join(tl)

blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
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
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'):
    t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block lines', blk.count('\n'), 'bytes', len(blk.encode('utf-8')))
