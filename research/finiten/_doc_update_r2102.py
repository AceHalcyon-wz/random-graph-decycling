import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2102.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2102-A（判否 D-347：$Q_3$ 的 $5$ 个残余桶对宽度 $\le3$ 的移动族无解——"搬移 $+$ 臂 $+$ 转置"框架在 $Q_3$ 上终止；$T\succeq0$ 不受影响）.**

(i) 判否（`COMPUTATIONALLY_VERIFIED`）：R2100-A 的 $5$ 个失败桶（坏对数 $16$ 一类的稠密桶）在把移动族放宽到"一次搬 $\le3$ 条边 $+$ 四类臂 $+$ 转置"后**仍不可匹配**。故该移动族在 $Q_3$ 上给出的是**真缺口**，而非宽度不足。

(ii) 结构读数：这些桶的坏对形状为 $F$ 含 $5$ 条边、$G$ 含 $7$ 至 $9$ 条边（$Q_3$ 共 $12$ 条边），即"两森林都很满"的稠密端；可用的正类像要求把"满"的 $G$ 拆出一条 $vw$ 型通路——而 $Q_3$ 上三点 $(0,1,6)$ 连 $vw$ 边都不存在。

(iii) 结论：在本口径下 $Q_3$ 上不存在由"搬移 $+$ 臂"生成的 Hall 证书。$T\succeq0$ 本身在 $Q_3$ 上仍由 $40\,501$ 个边重集的零负扫描支持，故缺口属**证书生成方式**而非不等式本身。

(iv) 影响：`§10.5` 队列的 ③（非注入论证）应提前——把 $T$ 写成环空间上的和并直接定号，是绕开本缺口的候选；"移动族"路线在 $3$-正则顶点传递图上不再推进。

状态：(i) 判否 D-347；(ii)(iii) 读数与结论；(iv) 影响；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2101-A')
L7 = L7.replace('最新 R = R2101-A', '最新 R = R2102-A', 1)
clause = (chr(65307) + '判否 D-347：$Q_3$ 的 $5$ 个残余桶对宽度 $\\le3$ 的移动族无解（框架在 $Q_3$ 上终止），'
          r'$T\succeq0$ 仍成立，故转入非注入论证（R2102-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2102-A' not in L7:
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
