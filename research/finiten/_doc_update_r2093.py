import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2093.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2093-A（残余的精确刻画：$F\in\mathrm{cl}(n_1)$ 禁含任何端边，故"情形 B"$\equiv$"该坏对完全不含三条端边"；路径转移的补覆盖读数）.**

(i) 结构性澄清（`PROVED`）：由 $F\in\mathrm{cl}(n_1)$，$u,v,w$ 在 $F$ 中互不连通，故 $F$ 不含任何连接两终端的路——特别地 $F$ **不含**三条端边 $uv,vw,uw$。于是 R2092-A(iii) 的"情形 B"（所有存在的端边都不在 $G\setminus F$）等价于：**该坏对 $(F,G)$ 完全不含任何端边**（既不在 $F$ 也不在 $G$）。这把残余从"某边落错了地方"收紧为"端边完全缺席"。

(ii) 路径转移（`COMPUTATIONALLY_VERIFIED`，`pathmove.py`）：对端边转移未覆盖的坏对，再试"把 $G$ 中 $u$--$v$（或 $v$--$w$、$u$--$w$）整条路 $P$ 搬入 $F$"（要求 $P\cap F=\varnothing$、$F\cup P$ 无圈且类对合法）。新增覆盖：$C_7$ $+17$（累计 $827/855$，$96\%$）、$W_4$ $+14$（$914/1062$，$86\%$）、$K_{3,3}$ $+64$（$6016/6624$，$90\%$）、$Q_3$ $+25\,208$（$346\,648/480\,480$，$72\%$）、$K_4$ $+0$（$72/76$，$94\%$）。

(iii) 账：端边转移（R2092-A）加路径转移后，覆盖率为 $72\%$--$96\%$；残余为端边缺席且路径转移失效的坏对（$Q_3$ 上 $28\%$）。这些残余正是需要用臂重分配与非端边集合搬移处理的部分。

(iv) 读法：$K_4$ 上路径转移零增益、$Q_3$ 上增益 $5\%$——两条路子的覆盖并不重叠太多，说明残余不是"端边的长版本"那么简单；这与 R2080-A 的三类臂失效成因（额外分量、臂空、无圈性）方向一致。

状态：(i) 澄清 `PROVED`；(ii) 门；(iii)(iv) 账与读法；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2092-A')
L7 = L7.replace('最新 R = R2092-A', '最新 R = R2093-A', 1)
clause = (chr(65307) + '残余精确化：$F\\in\\mathrm{cl}(n_1)$ 禁含端边 $\\Rightarrow$"情形 B"$=$"坏对完全不含端边"（`PROVED`）；'
          r'路径转移补覆盖至 $72\%$--$96\%$（R2093-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2093-A' not in L7:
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
