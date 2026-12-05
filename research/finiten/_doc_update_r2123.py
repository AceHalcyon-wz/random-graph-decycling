import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2123.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2123-A（判否 D-357：深度不受"桶内拥挤度"控制；深度是候选图的结构量而非计数）.**

(i) 判否（`COMPUTATIONALLY_VERIFIED`）：按三元组记录（桶内最大坏对数, 所需最小深度），样本显示二者无单调关系：$C_5$ 拥挤 $4$ 需深度 $1$；$C_6$ 拥挤 $8$--$10$ 需 $1$；$C_7$ 拥挤 $22$ 仍只需 $1$，而拥挤 $14$ 需 $2$；$K_{3,3}$ 拥挤 $16$ 需 $3$。故"深度 $\le$ 拥挤度"及任何仅由桶大小给出的上界均不成立。

(ii) 含义：深度取决于候选二分图的结构（哪些类格发生竞争），与桶内配对总数无关。这解释了为何 $C_7$（稀疏、长圈）比更密的 $K_{3,3}$ 更容易——竞争集中在少数"类格重叠"处。

(iii) 结论：纸面口的第①条改为"深度由候选图的结构参数界定"（如最大重叠类格的层数），第②条"桶内贪心成功"仍是核心；两条都须在结构层面而非计数层面陈述。

(iv) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；本块排除一类错误的界。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2122-A')
L7 = L7.replace('最新 R = R2122-A', '最新 R = R2123-A', 1)
clause = ('；判否 D-357：贪心深度不受桶内拥挤度控制，是候选图结构量（R2123-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2123-A' not in L7:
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
