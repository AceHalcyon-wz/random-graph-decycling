import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2092.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2092-A（端边转移引理：$uv$、$vw$、$uw$ 三边凡在 $G\setminus F$ 中即可单边注入，覆盖 $66\%$--$94\%$ 坏对；`PROVED` $+$ 零违例门）.**

(i) 引理（`PROVED`）：设 $F\in\mathrm{cl}(n_1)$、$G\in\mathrm{cl}(5)$、$e\in\{uv,vw,uw\}\cap(G\setminus F)$。则 $(F\cup\{e\},\,G-\{e\})$ 是合法好对，且对固定 $e$ 该映射是单射。
证明三步：(a) $F\cup e$ 是森林——$F$ 为森林且 $e$ 的两个端点分属 $F$ 的两个不同分量（$F$ 的三点互不连通）；其类恰为 $e$ 所连的那对（$uv$、$vw$ 或 $uw$）。(b) $G-e$ 是森林；$G$ 连通三点，删一条边恰把它分成两块，故 $\{u,v,w\}$ 中恰有一对仍连通；又 $e$ 本身就是所删的那条端边，故该对**不是** $e$ 的两端（森林中两端间的唯一路就是 $e$），于是 $\mathrm{cl}(G-e)$ 是**另外两对之一**。(c) 类对 $(e\text{ 的类},\ \mathrm{cl}(G-e))$ 属于允许集 $\{(ab),(ac),(bc)\}$；单射性由"把 $e$ 搬回"给出逆映射。

(ii) 机检（`COMPUTATIONALLY_VERIFIED`）：逐坏对、逐端边核验上述合法性并检查像不重复（同一边 $e$ 下）：$C_7$ $810/855$（$94\%$，零违例）、$K_4$ $72/76$（$94\%$）、$W_4$ $900/1062$（$84\%$）、$K_{3,3}$ $5952/6624$（$89\%$）、$Q_3$ $321\,440/480\,480$（$66\%$）——注入性违例全部为 $0$。

(iii) 残余：未被端边转移覆盖的坏对恰是"所有存在的端边都落在 $F$ 而不在 $G$"的情形（记作情形 B）。$Q_3$ 上情形 B 占 $33\%$、$C_7$ 上 $6\%$。这部分需要非端边的移动（臂重分配或非端边集合搬移）。

(iv) 读法：本引理把"最难处理的紧桶主边现象"（R2091-A(ii) 中 $u$--$v$ 边占多数）解释成一条无条件命题，并把剩余难度**精确集中到情形 B**——这是本弧首次把一个可观的坏对子集以 `PROVED` 方式闭合。

状态：(i) 引理 `PROVED`；(ii) 门；(iii) 残余刻画；(iv) 读法；$T\succeq0$ 仍 `CONJECTURAL`（残余 $=$ 情形 B），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2091-A')
L7 = L7.replace('最新 R = R2091-A', '最新 R = R2092-A', 1)
clause = (chr(65307) + '端边转移引理 `PROVED`：$uv,vw,uw$ 凡在 $G\\setminus F$ 中即可单边注入（覆盖 $66\\%$--$94\\%$ 坏对，零违例），'
          r'残余精确缩到"端边全在 $F$"的情形 B（R2092-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2092-A' not in L7:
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
