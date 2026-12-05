import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2099.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2099-A（正确口径下 $Q_3$ 的 Hall 门：$31/90\,451$ 桶失败、$12$ 锁死——$\{搬移+臂+转置\}$ 族仍不足；$T\succeq0$ 不受影响）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，`strict_hall.py`）：$Q_3$（三点 $(0,1,6)$）坏对 $480\,480$、桶 $90\,451$；正确口径 $\mathrm{GOOD}$ 加"像的转置"选项、宽度 $1$ 下仍有 **$12$ 个锁死对** 与 **$31$ 个桶级 Hall 失败**。同批脚本中 $K_{3,3}$（$6624/2375$）与 $W_4$（$1062/538$）零失败。

(ii) 汇总（正确口径 $+$ 转置，宽度 $1$）：$C_7$ 零失败、$K_4$ 零失败、$W_4$ 零失败、$K_{3,3}$ 零失败、$Q_3$ $31$ 桶失败。

(iii) 读法：移动族 $\{$单边/集合搬移 $+$ 四类臂重分配 $+\ \mathrm{id}$/转置$\}$ 在四个具名图上闭合 Hall，但在 $Q_3$ 上不足——说明"覆盖 $+$ 匹配"框架仍需扩族（或改判据）。R2097-A(ii) 的系数级结论不受影响：$Q_3$ 上 $T$ 的 $40\,501$ 个边重集仍零负。

(iv) 口径：坏对 $(F\in1,G\in5)$；$\mathrm{GOOD}=\{(vw,uv),(uv,uw),(vw,uw),(1,uw)\}$；Hall 为桶级精确匹配；三点互异、简单图、权重 $1$。

状态：(i)(ii) 门；(iii)(iv) 读法与口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2098-A')
L7 = L7.replace('最新 R = R2098-A', '最新 R = R2099-A', 1)
clause = (chr(65307) + '正确口径下 $Q_3$ 的 Hall 门 $31/90\\,451$ 桶失败、$12$ 锁死（$\\{搬移+臂+转置\\}$ 族仍不足；'
          r'$K_{3,3}$/$W_4$ 零失败），$T\succeq0$ 不受影响（R2099-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2099-A' not in L7:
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
