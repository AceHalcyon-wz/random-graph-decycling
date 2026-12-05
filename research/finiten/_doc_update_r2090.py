import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2090.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2090-A（立方体 $Q_3$：宽度 $1$ 有 $12$ 锁死对与 $16$ 失败桶，宽度 $2$ 全清——累计修复 $15/15$ 锁死、$24/24$ 桶）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，`q3run.py`）：$Q_3$（$8$ 顶点、$12$ 边）两个三点选取。
- $(0,1,6)$：坏对 $480\,480$、桶 $90\,451$；宽度 $1$ 下有 **$12$ 个锁死对** 与 **$16$ 个桶级 Hall 失败**；宽度 $2$ 修复 $16/16$ 桶，并解出 $12/12$ 锁死对（各至少一个合法像）。
- $(0,2,5)$：坏对 $522\,240$、桶 $102\,713$；宽度 $1$ 即零锁死、零失败。

(ii) 累计账：目前宽度 $1$ 的缺陷共 **$15$ 个锁死对**（R2082-A 的 $3$、本条 $12$）与 **$24$ 个桶级失败**（R2082-A $7$、R2088-A $1$、本条 $16$）；**宽度 $2$ 修复 $15/15$ 与 $24/24$**。宽度 $2$ 尚无已知未修复缺陷。

(iii) 读法：$Q_3$ 是首个同时出现两类缺陷的中等规模 $3$-正则顶点传递图，且缺陷在同一张图上被宽度 $2$ 全部清除——这支持把"宽度 $2$ 集合搬移 $+$ 四类臂重分配"作为 $T\succeq0$ 注入框架的候选一般形态（一般性仍 `OPEN`）。

(iv) 口径：三点互异、简单图、权重 $1$；宽度为一次搬移边数上界；臂重分配限四类（真中心与 $v$ 基点）；Hall 为桶级精确匹配。

状态：(i) 门；(ii) 累计账；(iii) 读法；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2089-A')
L7 = L7.replace('最新 R = R2089-A', '最新 R = R2090-A', 1)
clause = (chr(65307) + '$Q_3$：宽度 $1$ 有 $12$ 锁死与 $16$ 失败桶，宽度 $2$ 全清'
          r'（累计修复 $15/15$ 锁死、$24/24$ 桶；R2090-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2090-A' not in L7:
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
