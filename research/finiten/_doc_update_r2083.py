import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2083.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2083-A（D-344 的修补读数：允许一次搬两条边后，$3$ 个锁死对全部有合法像，各得 $2$ 个）.**

(i) 锁死对（`COMPUTATIONALLY_VERIFIED`）：$3$-连通 $n=7,m=12$ 实例中无两族移动像的三对写出如下。其一是 $F=\{(0,3),(2,5)\}$、$G=\{(0,4),(1,2),(3,6),(2,4),(5,6),(1,3)\}$；其二是 $F=\{(0,4),(5,6)\}$ 与另一 $G$；其三是 $F=\{(0,3),(2,5),(4,6)\}$ 与第一个 $G$。

(ii) 扩大族（`COMPUTATIONALLY_VERIFIED`）：允许一次搬移 $S\subseteq G\setminus F$ 且 $S$ 的边数 $\le2$，则三对**各有 $2$ 个合法像**（类对属于允许集、两个结果都是森林）。故 D-344 的锁死是"单边 $+$ 单臂移动不足"的局部现象，不是结构性障碍。

(iii) 边界：本条只验证了"搬至多两条边"对 $3$ 个锁死对的修补；$7$ 个桶级 Hall 失败是否也被修补未测（移动族放大会使匹配计算量骤增）。故 D-344 的"框架需扩大"判决保留，修补的具体宽度仍是 `OPEN`。

(iv) 读法：与 R2073-A 的"两族移动"相比，本条给出最小修补方向——把"单边转移"升级为"$\le2$ 边集合搬移"即可消除已知锁死；这与 R2074-A 的紧桶精确相消相容（集合搬移正好对应紧桶里的双射）。

状态：(i)(ii) 读数；(iii) 边界；(iv) 读法；$T\succeq0$ 仍 `CONJECTURAL`（注入框架的宽度 `OPEN`），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2082-A')
L7 = L7.replace('最新 R = R2082-A', '最新 R = R2083-A', 1)
clause = (chr(65307) + 'D-344 的锁死对在"一次搬 $\\le2$ 条边"的扩大族下全部有像（各 $2$ 个），'
          r'但桶级 Hall 失败是否修补未测（R2083-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2083-A' not in L7:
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
