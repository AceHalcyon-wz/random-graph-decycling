import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2098.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2098-A（正确口径下的重算门：加入"像的转置"选项后，$C_7$、$K_4$、$W_4$、$K_{3,3}$ 上宽度 $1$ 即零锁死、零桶失败）.**

(i) 转置选项（`PROVED`）：若 $(F',G')$ 是合法好对（类对在 $\mathrm{GOOD}$ 内），则其转置 $(G',F')$ 只要类对也在 $\mathrm{GOOD}$ 内，同样是合法好对；由于 $T$ 的项是 $Z$ 的乘积，两种次序都可计入同一正项。故移动族可显式包含"搬移后转置"这一自由。

(ii) 重算门（`COMPUTATIONALLY_VERIFIED`，`strict.py` 口径 $+$ 转置选项，宽度 $1$）：$C_7$（$855$ 坏对 / $352$ 桶）、$K_4$（$76$ / $55$）、$W_4$（$1062$ / $538$）、$K_{3,3}$（$6624$ / $2375$）——**零锁死、零桶级 Hall 失败**；宽度 $2$ 读数相同（不需更宽）。

(iii) 与 R2097-A 的关系：R2097-A(iv) 的"失败"读数是在**不含转置选项**的窄族上得到的（$K_4$ $1$、$W_4$ $22$、$K_{3,3}$ $50$ 桶）。加入转置后同一批图全部通过，故 R2069--R2096 的定性结论（覆盖 $+$ Hall 在具名图上闭合）在正确口径下仍成立，但**所有具体数字须以本条重算值为准**。

(iv) 口径：坏对 $(F\in 1,G\in 5)$；合法像类对 $\mathrm{GOOD}=\{(vw,uv),(uv,uw),(vw,uw),(1,uw)\}$；移动族 $=$ 单边/集合搬移 $+$ 四类臂重分配，每个像可再取转置；Hall 为桶级精确匹配。

状态：(i) 转置选项 `PROVED`；(ii) 重算门；(iii)(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2097-A')
L7 = L7.replace('最新 R = R2097-A', '最新 R = R2098-A', 1)
clause = (chr(65307) + '正确口径 $+$ "像的转置"选项下重算：$C_7$、$K_4$、$W_4$、$K_{3,3}$ 宽度 $1$ 即零锁死、零桶失败'
          r'（R2097-A 的失败读数系窄族所致；R2098-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2098-A' not in L7:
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
