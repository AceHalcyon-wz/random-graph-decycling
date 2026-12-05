import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2125.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2125-A（叶剥离 $+$ 圈闭式的合成族：单圈图且终端落在唯一圈上时 $T_{\rm c}\succeq0$）.**

(i) 推论（`PROVED`）：设 $H$ 可反复剥离"叶尖非终端"的叶边直到剩下一个含全部三终端的圈 $C_m$。则由 R2113-A(ii)（叶剥离闭合）与 R2109-A（圈族 $T_{\rm c}\succeq0$）得 $H$ 上 $T_{\rm c}\succeq0$。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：两个单圈样本——三角形 $+$ 两条悬挂路（$0$--$3$--$4$--$5$ 与 $1$--$6$，域内三元组 $11$ 个）、四边形 $+$ 两条悬挂路（域内 $12$ 个）——$T_{\rm c}$ 逐系数零负。

(iii) 覆盖：该族包含一切"单圈且三终端位于唯一圈、其余部分为挂在非终端点上的树"的图，是继纯圈族（R2109-A）与叶剥离族（R2113-A）之后的第三类能无条件闭合的无限族；三族互不包含（纯圈无叶、叶族无圈）。

(iv) 状态：$T_{\rm c}\succeq0$ 在该族上 `PROVED`；一般图 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2124-A')
L7 = L7.replace('最新 R = R2124-A', '最新 R = R2125-A', 1)
clause = ('；叶剥离与圈闭式合成出第三族：单圈且终端在唯一圈上时 $T_{\rm c}\succeq0$（R2125-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2125-A' not in L7:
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
