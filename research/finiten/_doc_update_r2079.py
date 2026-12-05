import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2079.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2079-A（Hall 门扩到 $n=8,m=11$（$75\,072$ 坏对、$13\,572$ 桶零失败）；$T\succeq0$ 门扩到 $n=10$）.**

(i) Hall 门（`COMPUTATIONALLY_VERIFIED`）：随机 $n=8,m=11$ 实例上坏对 $75\,072$、桶 $13\,572$，**无锁死对、桶级 Hall 零失败**。累计 Hall 门：$8$ 具名图 $3127$ 桶、$17$ 随机例 $16\,652$ 桶、$n=8,m=10$ 两例 $13\,248$ 桶、本条 $13\,572$ 桶——共 $46\,599$ 桶零失败，坏对共计 $170\,581$。

(ii) $T\succeq0$ 门（`COMPUTATIONALLY_VERIFIED`）：随机 $n=10,m=11$（$53\,058$ 单项）、$n=10,m=12$（$151\,740$）、$n=9,m=13$（$155\,131$）三例，负系数 $0$。累计：R2072-A 的 $1\,222\,549$ 单项加本条 $359\,929$，共 $1\,582\,478$ 单项零负，覆盖 $n\le10$、$m\le13$。

(iii) 读法：Hall 与 $T\succeq0$ 两个门现在处在同一量级（$10^5$ 级对象、$10^4$ 级桶），且 $n=8$ 的 Hall 与 $n=10$ 的 $T$ 门都把"反例窗口"推到大 $n$；这与 R2072-A(ii) 的"穷举 $n\le6$ 加随机 $n=7$--$10$"合成当前最强的机检边界。

(iv) 口径：三点互异、$F$ 类 $n_1$、$G$ 类 $5$、简单图、权重 $1$；Hall 的移动族为 R2073-A 的两族（臂 $+$ 单边转移），另含 $v$ 基点臂。

状态：(i)(ii) 门；(iii)(iv) 读法与口径；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 覆盖 $+$ 单射），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2078-A')
L7 = L7.replace('最新 R = R2078-A', '最新 R = R2079-A', 1)
clause = (chr(65307) + 'Hall 门扩到 $n=8,m=11$（累计 $170\,581$ 坏对 / $46\,599$ 桶零失败）与 '
          r'$T\succeq0$ 门扩到 $n=10$（累计 $1\,582\,478$ 单项零负；R2079-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2079-A' not in L7:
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
