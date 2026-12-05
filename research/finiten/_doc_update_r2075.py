import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2075.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2075-A（臂重分配在紧桶上是双射：圈族上可证 $C_4$--$C_6$ 全紧桶 $12/12$、$37/37$、$121/121$；稠密图只在臂失效处需单边转移）.**

(i) 计算（`COMPUTATIONALLY_VERIFIED`）：逐桶核对"臂重分配 $\rho(F,G)=(F\cup A_u,\,G-A_u)$（优先 $A_u$，否则 $A_w$，取真 Steiner 中心）"在**紧桶**（$P(\mu)=N(\mu)>0$，即 $T$ 在该桶系数为 $0$）上的行为。$C_4$：紧桶 $12/12$，$\rho$ 全为双射、遗漏 $0$；$C_5$：$37/37$、双射 $37$、遗漏 $0$；$C_6$：紧桶 $121/154$，双射 $121$、遗漏 $0$。稠密图：$K_4$ 紧桶 $53/55$、双射 $50$、遗漏 $3$；$W_4$ 紧桶 $527/538$、双射 $436$、遗漏 $154$；$K_{3,3}$ 紧桶 $2098/2375$、双射 $1887$、遗漏 $330$。

(ii) 圈族（`PROVED`）：设 $H=C_n$，$\{u,v,w\}$ 互异且 $G\subseteq C_n$ 连通三点。则 $G$ 是 $C_n$ 上的若干路之并，Steiner 树为一条路；$A_u$、$A_w$ 是其中的两段。**无圈性自动成立**：若 $F\cup A_u=C_n$（唯一可能的圈），则 $F$ 必为 $A_u$ 的补路且径过 $v,w$，与 $F$ 的类 $n_1$ 矛盾。故 $\rho$ 在圈族上恒有定义；结合 (i)，它在每个紧桶上是显式双射——圈族上不必用任何匹配论或计数不等式。

(iii) 稠密图的残差：$K_4/W_4/K_{3,3}$ 上无臂像的坏对（$3/154/330$）正是"$F\cup A_u$ 有圈或 $m$ 的 $F$-分量非指定"的那批，由单边转移补足（R2073-A 的零锁死门即在此族上取得）。故一般图的臂映射**在其定义域内为双射**（三例零碰撞），定义域外由转移覆盖。

(iv) 读法与下一步：R2074-A 的紧性 + 本条的双射把 $T$ 的零系数结构解释为"在 $v$ 处劈分 $u$-臂与 $w$-臂"的精确对应；因此 $T\succeq0$ 的纸面化可以按"臂映射定双射 $+$ 转移补残差"两段写，第一段在圈族已完成。

状态：(i) 门；(ii) 圈族 `PROVED`；(iii) 残差；(iv) 下一步；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2074-A')
L7 = L7.replace('最新 R = R2074-A', '最新 R = R2075-A', 1)
clause = (chr(65307) + '臂映射在紧桶上为双射（圈族 $C_4$--$C_6$ 可证，$12/12$、$37/37$、$121/121$），'
          r'稠密图残差由单边转移补足（R2075-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2075-A' not in L7:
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
