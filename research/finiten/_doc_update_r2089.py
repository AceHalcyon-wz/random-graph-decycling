import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2089.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2089-A（Petersen 与 $Q_3$ 上的 $\rho$-普查：碰撞率 $0.08\%$--$0.5\%$，紧桶上 $\rho$-双射率 $71\%$--$87\%$）.**

(i) 计算（`COMPUTATIONALLY_VERIFIED`，`arm_2076.py`）：Petersen（外五边形 $0..4$、内星 $5..9$）两个三点选取与立方体 $Q_3$：
- Petersen，三点 $(0,1,5)$：坏对 $32\,272\,128$，$\rho$ 有定义 $30\,793\,806$（$95.4\%$），碰撞 $25\,152$（$0.082\%$），紧桶 $1\,930\,084$、其中 $\rho$-双射 $1\,672\,401$（$86.6\%$）；
- Petersen，三点 $(0,2,6)$：坏对 $38\,031\,280$，有定义 $28\,110\,536$（$73.9\%$），碰撞 $138\,656$（$0.49\%$），紧桶 $2\,880\,282$、$\rho$-双射 $2\,040\,312$（$70.8\%$）；
- $Q_3$，三点 $(0,1,6)$：坏对 $480\,480$，有定义 $388\,788$（$80.9\%$），碰撞 $774$（$0.20\%$），紧桶 $82\,853$、$\rho$-双射 $62\,741$（$75.7\%$）。
随机 $n=7,m=8$ 三例作为对照：坏对 $2016/3360/2304$，碰撞 $16/0/0$。

(ii) 读法：D-342 的碰撞在 $3$-正则顶点传递图上显著但仍是小比例（$\le0.5\%$）；更值得注意的是**紧桶上 $\rho$-双射率只有 $71\%$--$87\%$**——即相当一部分紧桶需要 $\rho$ 之外的移动才能配成双射。这与 R2080-A 的三类臂失效成因、以及 D-344 的"宽度 $1$ 不足"互证：$\rho$ 不是紧桶双射的完整机制。

(iii) 对框架的含义：宽度 $2$ 候选族已修复全部已知缺陷，但本条的读数说明缺陷在大图上主要出现在**紧桶**（$T$ 系数为 $0$ 的桶），而紧桶占比很高（Petersen 上 $1.93$M/$2.88$M 个桶）。故下一步应先在紧桶上做"$\rho$ 补全"的结构分析，再谈宽度。

状态：(i) 普查；(ii)(iii) 读法；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 宽度与紧桶补全），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2088-A')
L7 = L7.replace('最新 R = R2088-A', '最新 R = R2089-A', 1)
clause = (chr(65307) + 'Petersen/$Q_3$ 的 $\\rho$-普查：碰撞率 $0.08\\%$--$0.5\\%$，紧桶上 $\\rho$-双射率 $71\\%$--$87\\%$'
          r'（缺陷集中在紧桶；R2089-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2089-A' not in L7:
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
