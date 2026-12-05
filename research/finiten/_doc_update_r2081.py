import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2081.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2081-A（$T\succeq0$ 门扩到 $n=11$ 与 $m=14$：$846\,125$ 单项零负，累计 $2\,428\,603$）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：随机实例——$n=11,m=12$ 两例（单项 $162\,864$ 与 $64\,854$）、$n=11,m=13$（$202\,473$）、$n=10,m=14$（$416\,934$）——负系数均为 $0$。

(ii) 累计：R2072-A 的 $1\,222\,549$、R2079-A 的 $359\,929$ 与本条 $846\,125$，共 $2\,428\,603$ 个单项零负；机检覆盖 $n\le11$、$m\le14$。

(iii) 读法：$T$ 的支撑随 $m$ 增大而迅速稀疏（$n=10,m=14$ 的 $416\,934$ 个边重集里多数系数为 $0$），这与 R2074-A 的桶级无松弛一致：$T\succeq0$ 的证据在大量单项上是"精确取零"，故"找负系数"的对抗搜索在大 $n$ 上反而更难奏效——这解释了本弧所有对抗门零违例的读数形态，而非暗示证明变易。

(iv) 口径：三点互异、$F$ 类 $n_1$、$G$ 类 $5$、简单图、权重 $1$、按边重集计数的符号扫描；不含 $t$ 代入。

状态：(i)(ii) 门与累计；(iii)(iv) 读法与口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2080-A')
L7 = L7.replace('最新 R = R2080-A', '最新 R = R2081-A', 1)
clause = (chr(65307) + '$T\\succeq0$ 门扩到 $n=11$ 与 $m=14$（累计 $2\,428\,603$ 单项零负；R2081-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2081-A' not in L7:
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
