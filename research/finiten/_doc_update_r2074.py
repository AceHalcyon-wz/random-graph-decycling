import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2074.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2074-A（桶级 Hall 的紧性：坏/好比的最大值恒为 $1$，多数桶取等 $\Rightarrow$ 紧桶上注入必须是双射）.**

(i) 计算（`COMPUTATIONALLY_VERIFIED`）：对每个边重集桶记 $P(\mu)$ 为四个正类 $(ab,ac,bc,n_1c)$ 的对数、$N(\mu)$ 为坏类 $(n_1,5)$ 的对数。在 $K_4$（$55$ 桶）、$W_4$（$538$）、$K_{3,3}$（$2375$）、$C_6$（$154$）、两个随机 $n=7,m=8$ 例（$782$、$627$）与一个随机 $n=8,m=10$ 例（$6642$）上：$\max_\mu N/P=1.0$（与 $T\succeq0$ 相容），中位数 $1.0$（除随机 $n=8$ 例为 $0.6$），最小值低至 $1/15$（$K_{3,3}$）与 $1/31$（随机 $n=8$ 例）。

(ii) 读法：中位数为 $1$ 意味着**过半桶上 $P=N$**，即 $T$ 在这些桶上的系数恰为 $0$。故紧桶上注入必须是**双射**，没有任何松弛；$T\succeq0$ 的相当一部分内容是精确相消，而非不等式松弛。这与 R2072-A(iii)“多数单项系数为 $0$”互相印证。

(iii) 对证明策略的约束：任何"计数不等式"式论证（逐项 $\ge$、加权平均、AM--GM、按类分离计数）在紧桶上必然失败，必须给出显式双射或对合。这与 R1346-A（十四族逐项判否）、D-294（分离计数判否）、R1890-A（因式分类判死）同向，并可统一解释为"紧桶无松弛"。

(iv) 口径：桶为边重集（含重复边的多重集）；$P$ 与 $N$ 都是精确整数计数，无采样、无 $t$ 代入。

状态：(i) 门；(ii) 紧性读法；(iii) 策略约束；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 覆盖 $+$ 紧桶双射），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2073-A')
L7 = L7.replace('最新 R = R2073-A', '最新 R = R2074-A', 1)
clause = (chr(65307) + '桶级 Hall 无松弛：$\\max N/P=1$ 且多数桶 $P=N$ '
          r'$\Rightarrow$ 紧桶上注入必须是双射（R2074-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2074-A' not in L7:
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
