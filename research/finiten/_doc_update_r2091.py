import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2091.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2091-A（紧桶的"均匀搬移"结构：单一（或两条）固定边集 $S$ 使 $F\mapsto F\cup S$ 成为整桶双射，覆盖 $92\%$--$98\%$ 的紧桶）.**

(i) 计算（`COMPUTATIONALLY_VERIFIED`，`unif.py`）：对每个紧桶（$N=P>0$）测试是否存在固定边集 $S\subseteq$ 桶，使映射 $F\mapsto F\cup S$（同时 $G\mapsto G-S$）在整桶上是坏对到好对的双射。$S$ 的大小为 $1$ 的结果：$C_7$ $337/337$（$100\%$）、$K_4$ $51/53$（$96\%$）、$W_4$ $491/527$（$93\%$）、$K_{3,3}$ $1815/2098$（$86\%$）、$Q_3$ $75\,860/82\,853$（$91.6\%$）。

(ii) 主边统计：这些"主边"$e^*$ 高度集中在 $u$--$v$ 边——$Q_3$ 的 $75\,860$ 个中 $50\,660$ 个是 $(0,1)$；$C_7$ 的 $337$ 个中 $307$ 个是 $(0,1)$；$W_4$ 的 $491$ 个中 $277$ 个是 $(0,1)$。故"把 $u$--$v$ 边从 $G$ 搬进 $F$"是紧桶最常用的统一双射。

(iii) 补两条边：对 (i) 未覆盖的紧桶再允许 $S$ 的大小为 $2$，覆盖率升到 $K_4$ $52/53$（$98\%$）、$W_4$ $502/527$（$95\%$）、$K_{3,3}$ $1937/2098$（$92\%$）、$Q_3$ $77\,684/82\,853$（$94\%$）。

(iv) 读法：多数紧桶的双射是**均匀**的（同一个 $S$ 对整桶），比"存在匹配"强得多；残余 $2\%$--$8\%$ 的紧桶不含均匀 $S$ 的大小 $\le2$ 模式，是本弧新识别出的精确瓶颈。下一步：刻画这些"非均匀紧桶"的结构，并检验它们是否由 $\rho$（臂重分配）或非均匀匹配处理。

状态：(i)(ii)(iii) 门与读数；(iv) 读法与残余；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 非均匀紧桶），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2090-A')
L7 = L7.replace('最新 R = R2090-A', '最新 R = R2091-A', 1)
clause = (chr(65307) + '紧桶的"均匀搬移"结构：固定边集 $S$（$|S|\\le2$）使 $F\\mapsto F\\cup S$ 成为整桶双射，'
          r'覆盖 $92\%$--$98\%$ 紧桶，主边多为 $u$--$v$ 边（R2091-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2091-A' not in L7:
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
