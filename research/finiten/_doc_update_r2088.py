import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2088.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2088-A（宽度 $1$ 与宽度 $2$ 的最大规模门：$905\,458$ 坏对、$154\,168$ 桶——宽度 $1$ 仅 $1$ 桶失败且宽度 $2$ 修复）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，脚本 `w2.py`）：$3$-连通 $n=8,m=13$ 两例。
- seed $1$：坏对 $905\,458$、桶 $154\,168$；宽度 $1$ 失败 $1$ 桶（锁死对 $0$），**宽度 $2$ 修复 $1/1$**，锁死仍 $0$；
- seed $2$：坏对 $865\,760$、桶 $144\,449$；宽度 $1$ 与 $2$ 均零失败、零锁死。

(ii) 累计读数：宽度 $1$ 的桶级失败共 $8$ 个（R2082-A 的 $7$ 与本条 $1$），分布在 $403\,120$ 个受检桶上（约 $0.002\%$）；**宽度 $2$ 修复 $8/8$**。锁死对累计 $3$（仅 R2082-A 那一例），宽度 $2$ 全消。

(iii) 读法：失败率随规模不增（$n=7,m=12$ 为 $7/38\,906$，$n=8,m=13$ 为 $1/154\,168$），且全部被宽度 $2$ 修复。故"宽度 $2$ 集合搬移"作为注入框架的候选形态得到目前最大规模的支撑；其一般性仍 `OPEN`。

(iv) 口径：三点互异、简单图、权重 $1$；宽度指一次搬移的边数上界；臂重分配仍限四类（真中心与 $v$ 基点）。

状态：(i) 门；(ii) 累计；(iii) 读法；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`（宽度 $2$ 一般性 `OPEN`），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2087-A')
L7 = L7.replace('最新 R = R2087-A', '最新 R = R2088-A', 1)
clause = (chr(65307) + '宽度 $1$/$2$ 最大规模门（$3$-连通 $n=8,m=13$：$905\,458$ 坏对、$154\,168$ 桶；'
          r'宽度 $1$ 仅 $1$ 桶失败、宽度 $2$ 修复；累计修复 $8/8$；R2088-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2088-A' not in L7:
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
