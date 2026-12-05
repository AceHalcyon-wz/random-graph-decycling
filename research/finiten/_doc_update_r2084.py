import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2084.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2084-A（宽度 $2$ 集合搬移修复 D-344 的全部缺陷：锁死 $3/3$ 有像、桶级 Hall 失败 $7/7$ 全过；另两例宽度 $1$ 本无缺陷）.**

(i) 修复（`COMPUTATIONALLY_VERIFIED`，脚本 `w2.py`）：在 R2082-A 的同一实例（$3$-连通 $n=7,m=12$，seed $1$）上，把移动族放宽到"一次搬移 $S\subseteq G\setminus F$ 且 $S$ 的边数 $\le2$"，再叠加四类臂重分配：
- 锁死对由 $3$ 降为 $0$（原 $3$ 对各得 $2$ 个像，R2083-A）；
- 桶级 Hall 失败由 $7$ 降为 $0$（$7$ 个失败桶**全部**可匹配）。
故该实例上 $T\succeq0$ 有显式的宽度 $2$ 单射证书。

(ii) 另两例（`COMPUTATIONALLY_VERIFIED`）：同参数 seed $2$、seed $3$（坏对 $147\,048$、$140\,448$；桶 $34\,088$、$32\,509$）上宽度 $1$ 本无缺陷（零锁死、零桶失败）⇒ 宽度 $1$ 的失效是**稀有**现象，非普遍。

(iii) 现状账：宽度 $1$ 反例 $1/3$（$3$-连通 $n=7,m=12$ 抽样），宽度 $2$ 在全部已知缺陷上修复 $100\%$（$3$ 锁死 $+$ $7$ 桶）。故当前对 $T\succeq0$ 的注入框架取"宽度 $2$ 集合搬移"为候选，其一般性（是否对一切图足够）`OPEN`。

(iv) 口径：宽度指一次搬移的边数上界；臂重分配仍限四类；Hall 为桶级精确匹配（增广路）；权重 $1$、三点互异、简单图。

状态：(i)(ii) 读数；(iii) 现状账；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`（宽度 $2$ 的一般性 `OPEN`），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2083-A')
L7 = L7.replace('最新 R = R2083-A', '最新 R = R2084-A', 1)
clause = (chr(65307) + '宽度 $2$ 集合搬移修复 D-344 全部缺陷（锁死 $3/3$、桶失败 $7/7$；'
          r'另两例宽度 $1$ 本无缺陷），宽度 $2$ 的一般性 `OPEN`（R2084-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2084-A' not in L7:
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
