import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2129.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2129-A（真类标号下的多元 MTP 门：$C_5,K_4,W_4,K_{3,3}$、三棱柱全部三元组逐单项零负）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，多元/逐边权）：以真类标号（R2106-A(ii) 口径）重算 $T_{\rm c}$ 的逐单项系数——即 MTP 的真正形态（每个边重集一个系数）——在 $C_5$（$10$ 三元组）、$K_4$（$4$）、$W_4$（$10$）、$K_{3,3}$（$20$）、三棱柱（$20$）的**全部互异三元组**上零负，共 $64$ 个三元组零违例。

(ii) 意义：此前的多元门（R2072-A、R2079-A、R2105-A 等）均用倒置标号的 `clsmask` 计算，R2106-A(i) 已宣布作废；本块是**用正确标号重建的第一批多元门**，恢复了 MTP 在小图上的实证基础。

(iii) 与单变量门的关系：R2116-A 的 $101$ 例 $\theta$ 与 R2126-A 的系数门是单变量（全体边权取 $t$），弱于本块的多元门；两套口径分别对应"$T_{\rm c}\succeq0$"（单变量）与"MTP"（多元）。

(iv) 状态：MTP 在所列五图族上 `COMPUTATIONALLY_VERIFIED`；一般图 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2128-A')
L7 = L7.replace('最新 R = R2128-A', '最新 R = R2129-A', 1)
clause = ('；真类标号下重建多元 MTP 门（5 图族 64 三元组零违例，R2129-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2129-A' not in L7:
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
