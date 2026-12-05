import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2086.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2086-A（$T\succeq0$ 门扩到 $n=13$：单例 $1\,386\,072$ 单项零负，累计 $5\,243\,896$；另记一处退化口径例）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：随机 $n=13,m=15$ 实例上按边重集计数共 $1\,386\,072$ 个单项，负系数 $0$。

(ii) 累计：R2072-A $1\,222\,549$、R2079-A $359\,929$、R2081-A $846\,125$、R2085-A $1\,429\,221$ 与本条 $1\,386\,072$，共 $5\,243\,896$ 个边重集零负；机检覆盖 $n\le13$、$m\le15$。

(iii) 退化口径例（`D-345` 登记）：同一批次的 $n=13,m=14$ 随机实例上 第 $5$ 类森林不存在（不存在把 $u,v,w$ 连通的森林），此时 $T=ab+ac+bc+n_1c$ 自动非负，门读数为空（$0$ 个单项）。此类实例不应计入"零违例"分母；本条已剔除。

(iv) 口径：三点互异、简单图、权重 $1$、全变量符号扫描；第 $5$ 类森林不存在 的实例按 (iii) 单独登记。

状态：(i)(ii) 门与累计；(iii) 退化例登记；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`（注入宽度 $2$ 的一般性 `OPEN`），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2085-A')
L7 = L7.replace('最新 R = R2085-A', '最新 R = R2086-A', 1)
clause = (chr(65307) + '$T\\succeq0$ 门扩到 $n=13$（单例 $1\,386\,072$ 单项零负，累计 $5\,243\,896$；'
          r'第 $5$ 类森林不存在 的退化例按 D-345 单独登记；R2086-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2086-A' not in L7:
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
