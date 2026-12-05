import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2085.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2085-A（$T\succeq0$ 门扩到 $n=12$：单例 $998\,598$ 单项零负，累计 $3\,857\,824$）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：随机 $n=12,m=13$（单项 $430\,623$）与 $n=12,m=14$（$998\,598$）两例，负系数均为 $0$。

(ii) 累计：R2072-A 的 $1\,222\,549$、R2079-A 的 $359\,929$、R2081-A 的 $846\,125$ 与本条 $1\,429\,221$，共 $3\,857\,824$ 个边重集零负；机检覆盖 $n\le12$、$m\le14$。

(iii) 读法：单例近 $10^6$ 个边重集仍无负系数，与 R2074-A 的"桶级无松弛 + 大量系数恰为 $0$"一致；$T$ 的非零支撑相对于边重集全空间极小。这既抬高了"反例须极高位"的门槛，也说明**逐单项证明不可能存在**（非零单项太少，绝大多数是精确相消）。

(iv) 口径：三点互异、简单图、权重 $1$、按边重集计数的全变量符号扫描。

状态：(i)(ii) 门与累计；(iii)(iv) 读法与口径；$T\succeq0$ 仍 `CONJECTURAL`（注入宽度 $2$ 的一般性 `OPEN`），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2084-A')
L7 = L7.replace('最新 R = R2084-A', '最新 R = R2085-A', 1)
clause = (chr(65307) + '$T\\succeq0$ 门扩到 $n=12$（单例 $998\,598$ 单项零负，累计 $3\,857\,824$；R2085-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2085-A' not in L7:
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
