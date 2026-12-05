import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2080.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2080-A（臂失效对的分类：$C_m$ 归属与无圈性的四分；"$C_m$ 为额外分量"为最大单因）.**

(i) 普查（`COMPUTATIONALLY_VERIFIED`）：定义臂失效对为"$\rho$ 无像"的坏对（$F\in n_1$、$G\in 5$）。$W_4$ 上共 $157/1062$，$K_{3,3}$ 上共 $348/6624$。按 $m$ 的 $F$-分量 $C_m$ 归属分类：$W_4$ 为 $C_m$ 额外 $27$、$=u$ $65$、$=w$ $65$；$K_{3,3}$ 为额外 $120$、$=u$ $56$、$=v$ $4$、$=w$ $168$。

(ii) 无圈性交叉：$W_4$ 的失效对中 $F\cup A_u$ 无圈 $56$、有圈 $37$、$A_u$ 空 $64$；$F\cup A_w$ 对应 $56$、$37$、$64$。$K_{3,3}$ 为 $266$、$42$、$40$ 与 $170$、$18$、$160$。

(iii) 读法：三类成因互不包含——(甲) $C_m$ 为额外分量（两臂都把 $u$ 或 $w$ 与额外分量合并，类仍为 $n_1$，与 $G-A$ 的类不配）；(乙) 臂空（$m$ 与某端点重合）；(丙) 无圈性失败。故覆盖定理的纸面证明须对这三类分别给转移/重分配，不能只处理一类。这也解释了为何 R2073-A 的"两族移动"覆盖零锁死必须同时含臂与单边转移。

(iv) 口径：计数为精确整数；$A_u$、$A_w$ 取真 Steiner 中心；"空"指 $m=u$ 或 $m=w$ 使对应臂无边。

状态：(i) 普查；(ii) 交叉表读数；(iii) 读法；(iv) 口径；覆盖定理仍 `OPEN`（残余三类成因），$T\succeq0$ 仍 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2079-A')
L7 = L7.replace('最新 R = R2079-A', '最新 R = R2080-A', 1)
clause = (chr(65307) + '臂失效对按 $C_m$ 归属与无圈性分为三类（额外分量 / 臂空 / 有圈；'
          r'$W_4$ $157$、$K_{3,3}$ $348$），覆盖定理须三类分治（R2080-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2080-A' not in L7:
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
