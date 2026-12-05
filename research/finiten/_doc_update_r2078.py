import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2078.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2078-A（Hall 门扩到 $n=8$：$40\,392$ 坏对、$13\,248$ 桶零失败；$\rho$-碰撞普查 $12$ 组与判否 D-343）.**

(i) $n=8$ 的 Hall 门（`COMPUTATIONALLY_VERIFIED`）：两个随机 $n=8,m=10$ 实例（三点互异、$uv,vw\notin E$）：坏对 $23\,400$ 与 $16\,992$、桶 $8406$ 与 $4842$，**无锁死对、桶级 Hall 零失败**。累计：$8$ 具名图 $3127$ 桶、$17$ 个随机例 $16\,652$ 桶、$n=8$ 两例 $13\,248$ 桶——共 $33\,027$ 桶零失败，坏对共 $95\,509$。

(ii) $\rho$-碰撞普查（`COMPUTATIONALLY_VERIFIED`）：$W_4$ 与 $K_{3,3}$（两种三点选取）上 $\rho$-碰撞共 $12$ 组，每组恰含 $2$ 个坏对；其中 $10/12$ 组满足"双边单边交换"——存在边 $e,e'$ 使 $F_2=F_1-e'+e$、$G_2=G_1-e+e'$（即 R2070-A(iii) 的 twin-exchange）；另 $2$ 组（$K_{3,3}$）的交换涉及多条边。

(iii) 判否 D-343：像的 $G$ 侧等于两原像 $G$ 之交**不成立**（$0/12$）。故"twin-repair $=$ 把交换对合并成一个像"的朴素读法错误；碰撞修复必须依赖桶内重分配（即 Hall 本身），不能由局部交换规则给出。这与 D-340（两类局部规则判否）同向。

(iv) 现状账：$T\succeq0$ 的两个分量现为——覆盖（$0/193\,184$ 锁死，R2073-A）、单射（$0/33\,027$ 桶 Hall 失败）；后者无纸面论证，且 (ii) 说明其修复机制是全局的。四个无穷族（$C_n$、$\theta$、$K_{2,m}$、森林）由 $\rho$-单射直接给出。

状态：(i) 门；(ii) 普查；(iii) 判否 D-343；(iv) 账；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2077-A')
L7 = L7.replace('最新 R = R2077-A', '最新 R = R2078-A', 1)
clause = (chr(65307) + 'Hall 门扩到 $n=8$（$95\,509$ 坏对 / $33\,027$ 桶零失败），'
          r'$\rho$-碰撞 $12$ 组（$10/12$ 双边单边交换）且"像$=$交"判否 D-343（R2078-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2078-A' not in L7:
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
