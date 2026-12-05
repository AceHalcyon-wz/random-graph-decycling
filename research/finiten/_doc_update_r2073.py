import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2073.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2073-A（覆盖定理形态收紧：只需"臂重分配 $+$ 单边转移"，基交换可删；$193\,184$ 坏对零锁死）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：把移动族收紧为仅
$$\big\{\text{单边转移 }(F+e,G-e)\big\}\ \cup\ \big\{\text{路径重分配 }(F\cup A,\ G-A)\big\},$$
其中路径 $A$ 取四类：真 Steiner 中心到 $u$、到 $w$ 的臂，以及 $v$ 到 $u$、$v$ 到 $w$ 的路径。**不使用基交换**。在此族下：$7$ 个具名图（$C_4,C_5,K_4,W_4,K_{3,3}$、五棱锥、蝴蝶）坏对 $8034$、$9$ 个随机例（$n=6$--$7$、$m=7$--$9$）坏对 $19\,310$、以及 $n=8,m=10$（$18\,156$）、$n=8,m=11$（$100\,152$）、$n=7,m=11$（$47\,532$）各一例——合计 $193\,184$ 坏对，**无锁死对**（$0$）。

(ii) 结构读法（`PROVED` 的两步）：四类路径重分配都由唯一路引理给出确定的类对（$G-A_u\in\mathrm{cl}(vw)$、$G-A_w\in\mathrm{cl}(uv)$、$G-A^{v}_{u}$ 与 $G-A^{v}_{w}$ 由 $v$ 的可达结构定类），单边转移由端点所在的 $F$-分量定类；故覆盖定理的证明只需"按 $C_m$ 的归属与 $F\cup A$ 的无圈性"分类讨论，不含任何匹配论内容。基交换之所以可删，是因为它在本弧中只用来修补 D-341 的错误臂族（R2070-A(ii) 的读数已由 R2071-A 勘误）。

(iii) 与单射的关系：覆盖解决"每个坏对至少有一个像"，Hall 解决"像不冲突"；两者独立。R2073-A 把前者从"四族移动"降到"两族移动"，从而使纸面证明的目标只剩两个互不纠缠的部分。

(iv) 口径：以上均为 $\{u,v,w\}$ 互异、$F$ 类 $n_1$、$G$ 类 $5$、$H$ 为简单图、权重 $1$ 的计数口径；未含多重图与 $t$ 的代入。

状态：(i) 门；(ii) 结构读法；(iii) 与单射的关系；(iv) 口径；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 覆盖定理 $+$ Hall），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""").replace(chr(92) + 'm', chr(92) + 'm')


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2072-A')
L7 = L7.replace('最新 R = R2072-A', '最新 R = R2073-A', 1)
clause = (chr(65307) + '$T' + BS + r'succeq0$ 的覆盖定理收紧为"真中心臂 $+$ '
          r'$v$ 基点臂 $+$ 单边转移"（基交换可删），$193\,184$ 坏对零锁死（R2073-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2073-A' not in L7:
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
