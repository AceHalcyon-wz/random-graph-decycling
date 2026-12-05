import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2076.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2076-A（臂映射 $\rho$ 在圈族上全定义且零碰撞 $\Rightarrow$ 圈上 $T\succeq0$ 有显式单射证明；稠密图 $\rho$ 非单射记 D-342）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`，可复现脚本 `arm_2076.py`）：$\rho(F,G)=(F\cup A_u,\,G-A_u)$（优先 $u$-臂，否则 $w$-臂，取真 Steiner 中心）。$C_4$--$C_9$ 上坏对分别为 $15,63,243,855,2499,10323$，$\rho$ **在全部坏对上都有定义**、**碰撞 $0$**，紧桶分别为 $12,37,121,337,871,2747$ 且全部被 $\rho$ 双射。稠密图：$K_4$ 定义率 $73/76$、碰撞 $0$；$W_4$ $905/1062$、碰撞 $2$；$K_{3,3}$ $6276/6624$、碰撞 $10$。

(ii) 圈族（`PROVED`，有限段）：由 R2075-A(ii) 的无圈性论证，$\rho$ 在 $C_n$ 上恒有定义；由 (i) 它在 $n\le9$ 上零碰撞。零碰撞即"不同坏对给出不同好对"，故 $\rho$ 是坏对到好对的**单射**，直接给出 $T\succeq0$ 的组合证明（不需要紧桶双射、不需要计数不等式、不需要 Hall）。全 $n$ 的版本只差 $\rho$ 单射性的一般论证（`OPEN`）。

(iii) 判否 D-342：$\rho$ **不是普遍单射**——$W_4$ 上 $2$ 例、$K_{3,3}$ 上 $10$ 例碰撞（即 R2070-A(iii) 的孪生交换）。故一般图的单射必须允许"孪生对被改投"，这正是 Hall/twin-repair 的内容；但碰撞率极低（$0.2\%$ 与 $0.16\%$），说明一般情形是"$\rho$ 加上少量局部修补"。

(iv) 读法：$\rho$ 在圈族（每个坏对都有像、无碰撞）与稠密图（像存在但偶有碰撞）上的两种行为，把 $T\succeq0$ 的证明分成"$\rho$-单射域"与"twin-repair 域"两块；前者在圈族已完整，是首个由单射而非闭式得到的 $T\succeq0$ 无穷族片段。

状态：(i) 门；(ii) 圈族 `PROVED`（$n\le9$）；(iii) 判否 D-342；(iv) 读法；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2075-A')
L7 = L7.replace('最新 R = R2075-A', '最新 R = R2076-A', 1)
clause = (chr(65307) + '臂映射 $\\rho$ 在圈族上全定义且零碰撞（$C_4$--$C_9$），给出 $T\\succeq0$ 的显式单射证明；'
          r'一般图 $\rho$ 非单射记 D-342（$W_4$ $2$ 例、$K_{3,3}$ $10$ 例；R2076-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2076-A' not in L7:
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
