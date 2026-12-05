import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2094.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2094-A（分量级端边转移引理：$G\setminus F$ 中落在 $u$--$v$ 路上且连通 $C_u,C_v$ 的边即可注入，覆盖 $93\%$--$98\%$ 坏对、零违例；附 $n=14$ 的 $T$ 门）.**

(i) 引理（`PROVED`）：设 $F\in\mathrm{cl}(n_1)$、$G\in\mathrm{cl}(5)$，$e\in G\setminus F$ 落在 $G$ 的 $u$--$v$ 路上，且 $e$ 的两端分别位于 $F$ 的分量 $C_u$ 与 $C_v$。则 $(F\cup\{e\},\,G-\{e\})$ 是合法好对。
证明：$e$ 两端属不同 $F$-分量 $\Rightarrow F\cup e$ 无圈，且其类为 $uv$（$u,v$ 被并为一体、$w$ 仍分离）。又 $e$ 在 $u$--$v$ 路上 $\Rightarrow G-e$ 中 $u$ 与 $v$ 断开；森林删一边后 $\{u,v,w\}$ 恰剩一对连通，该对只能是 $vw$ 或 $uw$。两类对 $(uv,vw)$、$(uv,uw)$ 均在允许集。对 $v$--$w$ 路与 $u$--$w$ 路同理（类对分别为 $(vw,\cdot)$、$(uw,\cdot)$）。单射性由"搬回 $e$"给出。

(ii) 机检（`COMPUTATIONALLY_VERIFIED`，`compterm.py`）：逐坏对核验上述构造的合法性与像的不重复：$C_7$ $844/855$（$98\%$）、$K_4$ $75/76$（$98\%$）、$W_4$ $1033/1062$（$97\%$）、$K_{3,3}$ $6472/6624$（$97\%$）、$Q_3$ $448\,382/480\,480$（$93\%$）——**引理违例全部为 $0$**。

(iii) 与 R2092-A 的关系：R2092-A 是"$e$ 恰为端边 $uv$"的特例；本条的 $e$ 只需连通 $C_u$ 与 $C_v$ 并落在路上，故它适用于**不含端边的图**（如 $Q_3$ 的 $vw$、$uw$ 不存在）。覆盖由 $66\%$--$94\%$ 升到 $93\%$--$98\%$。

(iv) 残余：未被覆盖的坏对满足"三条终端路都没有 $C_{a}$--$C_{b}$ 型跨界边"（记作情形 C）。$Q_3$ 上占 $7\%$、其余四图 $2\%$--$3\%$。这是本弧得到的最小残余。

(v) $T$ 门（`COMPUTATIONALLY_VERIFIED`）：随机 $n=14,m=16$ 实例上按边重集计数共 $7\,236\,054$ 个单项、负系数 $0$；累计 $12\,479\,950$ 单项零负（$n\le14$、$m\le16$）。

状态：(i) 引理 `PROVED`；(ii)(v) 门；(iii)(iv) 覆盖与残余；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 情形 C），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2093-A')
L7 = L7.replace('最新 R = R2093-A', '最新 R = R2094-A', 1)
clause = (chr(65307) + '分量级端边转移引理 `PROVED`（$e$ 落在 $u$--$v$ 路且连通 $C_u,C_v$ 即可注入），覆盖 $93\\%$--$98\\%$ 坏对、零违例，'
          r'残余缩到情形 C；$T$ 门累计 $12\,479\,950$ 单项零负（$n\le14,m\le16$；R2094-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2094-A' not in L7:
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
