import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2124.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2124-A（$C_8$ 入门：深度 $\le2$ 全闭合；三棱柱无定义域三元组）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：$C_8$ 抽样 $5$ 个定义域三元组（各 $1\,119$--$2\,255$ 桶），深度 $1$ 的失败桶为 $0,0,12,10,0$，深度 $2$ 全部归零。故 $C_8$ 的逐桶证书亦完整。

(ii) 空例：三棱柱（$C_3\times K_2$）任意三点中必有一对相邻，故无定义域三元组，与 R2105-A 的 $3$-正则族门互补（后者只看域外三元组）。

(iii) 阶梯更新：$C_5$、$C_6$、$C_8$ 深度 $1$ 已足；$C_7$ 需 $2$；$K_{3,3}$ 需 $3$。稀疏圈族的深度不随 $n$ 增大而上升（$C_8$ 与 $C_6$ 同档），进一步支持"深度只在稠密/正则处抬升"。

(iv) 状态：$T_{\rm c}\succeq0$ 在 $C_5$--$C_8$、$K_{3,3}$ 上由证书 `PROVED`；一般图 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2123-A')
L7 = L7.replace('最新 R = R2123-A', '最新 R = R2124-A', 1)
clause = ('；$C_8$ 入门深度 $\le2$ 全闭合，三棱柱无定义域三元组（R2124-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2124-A' not in L7:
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
