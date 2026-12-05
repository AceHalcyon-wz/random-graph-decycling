import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2097.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2097-A（勘误 D-346：类对有序性记账错误——R2069--R2096 的覆盖/Hall/$\rho$ 读数全部作废并重算；系数级结论不受影响）.**

(i) 错误（`D-346`）：$T$ 的四个正项是**有序对**（首因子的类 $=$ $F$ 的类）：$(uv,vw)$、$(uw,uv)$、$(uw,vw)$、$(uw,1)$；负项为 $(5,1)$。此前把"允许类对"取成两种次序的并集，比正确口径大一倍，故 R2069--R2096 中一切以该集合判定的覆盖、Hall、$\rho$-单射读数偏乐观，**作废**。

(ii) 正确口径：改用坏对 $(F\in 1,\ G\in 5)$（负项的倒序，逐个对应），则合法像的类对恰为
$$\mathrm{GOOD}=\{(vw,uv),\ (uv,uw),\ (vw,uw),\ (1,uw)\}.$$

(iii) 推论：端边转移只在 $e=vw$ 时**无条件**成立（$G-e$ 的类为 $uv$ 或 $uw$，两者都在 GOOD）；$e=uv$ 仅当 $G-e\in uw$；$e=uw$ 永不成立。故 R2092-A 的普适形态应改述为"$vw$-端边转移"。

(iv) 重算（`strict.py`，正确口径）：Hall 门——$C_7$ 零失败；$K_4$ $1$ 桶 / $1$ 锁死；$W_4$ $22$ 桶 / $28$ 锁死；$K_{3,3}$ $50$ 桶 / $40$ 锁死。$\rho$-臂映射——$C_4$ 定义 $9/15$、紧桶双射 $6/12$；$C_5$ $49/63$、$23/37$；$Q_3$ 定义 $201\,638/480\,480$、紧桶双射 $30\,478/82\,853$。均匀单边覆盖（紧桶）——$C_7$ $261/337$、$K_4$ $51/53$、$W_4$ $491/527$、$K_{3,3}$ $2002/2098$、$Q_3$ $65\,112/82\,853$。

(v) 不受影响（系数级，按产品计数与次序无关）：$T\succeq0$ 的机检门（$n\le14$、$m\le16$、累计 $12\,479\,950$ 单项零负）；恒等式 $T=ab+ac+bc+n_1c-n_1e$（R2069-A(i)）；以及 $Z$ 的全部闭式。

(vi) 待办：在正确口径下重建覆盖与 Hall 的整套读数；$C_n$、$\theta$、$K_{2,m}$ 的"显式单射证明"须重核（$C_4$ 上 $\rho$ 已不成立：$9/15$）。

状态：(i) 勘误；(ii)(iii) 正确口径与推论；(iv) 重算；(v) 不受影响者；(vi) 待办；$T\succeq0$ 仍 `CONJECTURAL`（注入侧读数回退），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2096-A')
L7 = L7.replace('最新 R = R2096-A', '最新 R = R2097-A', 1)
clause = (chr(65307) + '勘误 D-346（类对有序性记账错误）：R2069--R2096 的覆盖/Hall/$\\rho$ 读数作废并按正确口径重算'
          r'（$C_7$ 零失败、$K_4$ $1$、$W_4$ $22$、$K_{3,3}$ $50$ 桶失败；$C_4$ 上 $\rho$ 仅定义 $9/15$），系数级门不受影响（R2097-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2097-A' not in L7:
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
