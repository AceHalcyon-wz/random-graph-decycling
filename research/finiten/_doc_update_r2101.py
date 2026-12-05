import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2101.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2101-A（$vw$-端边定理：凡桶含 $vw$ 边则均匀搬移给出整桶单射，Hall 在该桶成立；$1854$ 桶零违例）.**

(i) 定理（`PROVED`）：设 $H$ 含边 $vw$，$\mu$ 为含 $vw$ 的边重集，坏对 $(F,G)$ 满足 $F\in\mathrm{cl}(n_1)$、$G\in\mathrm{cl}(5)$、$F\uplus G=\mu$。则
(a) $vw\in G\setminus F$：由 $F\in\mathrm{cl}(n_1)$，$F$ 不含连接两终端的任何边，故 $vw\notin F$；而 $vw\in\mu=F\uplus G$，故 $vw\in G$。
(b) $(F\cup\{vw\},\,G-\{vw\})$ 是合法好对：$F\cup vw$ 无圈且类为 $vw$；$G-vw$ 是森林，删去 $vw$ 后 $\{u,v,w\}$ 恰剩一对连通，该对不是 $vw$ 本身，故为 $uv$ 或 $uw$；类对 $(vw,uv)$ 与 $(vw,uw)$ 都在 $\mathrm{GOOD}$ 内。
(c) 该映射以"把 $vw$ 搬回"为逆，故是整桶单射。于是**含 $vw$ 的桶上 Hall 条件成立**。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$C_7$（三点 $(0,1,2)$）$268$ 桶、$K_4$（$(0,2,3)$）$27$ 桶、$W_4$（$(0,1,2)$）$277$ 桶、$K_{3,3}$（$(0,1,3)$）$1282$ 桶——含 $vw$ 边的桶共 $1854$ 个，均匀搬移全部给出单射、违例 $0$。

(iii) 地位：本条是正确口径下**唯一无条件**的端边定理（R2092-A 的普适形态已在 R2097-A(iii) 被收紧）。它把"含 $vw$ 的桶"一次性从残余中剔除；残余只余"不含 $vw$ 边的桶"。

(iv) 口径：坏对 $(F\in1,G\in5)$；$\mathrm{GOOD}=\{(vw,uv),(uv,uw),(vw,uw),(1,uw)\}$；三点互异、简单图、权重 $1$。

状态：(i) 定理 `PROVED`；(ii) 门；(iii)(iv) 地位与口径；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 不含 $vw$ 的桶），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2100-A')
L7 = L7.replace('最新 R = R2100-A', '最新 R = R2101-A', 1)
clause = (chr(65307) + '$vw$-端边定理 `PROVED`：桶含 $vw$ 边则均匀搬移给出整桶单射（$1854$ 桶零违例），'
          r'Hall 在该类桶上成立；残余只余"不含 $vw$ 的桶"（R2101-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2101-A' not in L7:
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
