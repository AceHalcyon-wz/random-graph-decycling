import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-02_pre_r2134.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2134-A（搬移合法性勘误、方向引理、臂切三型与 $v$-锁死障碍定理）.**

(i) 合法性勘误（`PROVED`）：R2133-A(vi) 的"任意 $A\subseteq G$"应为 $A\subseteq G\setminus F$。理由：重集 $F\uplus G$ 的两副本可分，把 $G$ 中已与 $F$ 共有的边搬到 $F$ 会使 $F$ 出现两条同边（简单图中的 $2$-圈），既非森林也不保重集。按合法条件重跑全部扫描，R2133-A 的计数不变（$K_{3,3}$ 的 $18$ 对待 $\vert A\vert=2$、其余全部 $\vert A\vert=1$；规范规则碰撞仍为 $W_4$ 一桶、$K_{3,3}$ 十二桶）。

(ii) 方向引理（`PROVED`）：若 $B\subseteq F\setminus G$ 使 $G\cup B$ 仍为森林，则 $\mathrm{cl}(G\cup B)=5$，而单格表中 $S(\cdot,5)\in\{-1,0\}$ 永不为正。故**正贡献只能由"$G$-边搬到 $F$"产生**：从 $(1,5)$ 对出发，任何落到五正格的合法搬移都必须同时抬高 $F$ 的连通、压低 $G$ 的连通。

(iii) 臂切三型（`PROVED`）：设 $G\in5$，$m$ 为 $u,v,w$ 的 Steiner 中位点，某终端的臂为该终端到 $m$ 的唯一路。切 $u$-臂上任一边得 $\mathrm{cl}(G-e)=vw$；切 $v$-臂得 $uw$；切 $w$-臂得 $uv$（该终端与另两点断开，另两点经 $m$ 仍连通）。若再有 $e$ 的两端落在不同 $F$-分量（$F\in1$，此时自动 $e\notin F$），则 $F+e$ 为森林且 $\mathrm{cl}(F+e)\in\{1,uv,vw,uw\}$，于是：$v$-臂的任意穿越边恒给好对（$S\ge1$，因 $(1,uw),(uv,uw),(vw,uw),(uw,uw)$ 四格皆正）；$u$-臂穿越边给好对当且仅当 $\mathrm{cl}(F+e)\in\{uv,uw\}$（$e$ 在 $F$ 中把 $C_u$ 与 $C_v$ 或 $C_w$ 合并）；$w$-臂对称（需 $\{vw,uw\}$）。

(iv) $v$-锁死障碍定理（`PROVED`）：设 $m\ne v$ 且 $v$-臂每条边都是 $F$-内边。则不存在合法搬移 $A\subseteq G\setminus F$ 使 $\mathrm{cl}(G-A)=uw$ 且 $F\cup A$ 为森林。证明：$G$ 为森林，$v$ 到 $\{u,w\}$ 的唯一路恰是 $v$-臂，故 $\mathrm{cl}(G-A)=uw$ 迫使 $A$ 含 $v$-臂的一条边 $e$；锁死给 $e$ 两端在 $F$ 中同分量且 $e\notin F$，故 $F\cup A$ 含圈。

(v) 门（`COMPUTATIONALLY_VERIFIED`）：九族按 $A\subseteq G\setminus F$、$\vert A\vert\le2$ 穷举。(a) $v$-锁死对数：$C_3,C_4,C_5$ 各 $0$，菱形 $1$、$K_4$ $1$、$W_4$ $25$、$K_{3,3}$ $132$、五点路加弦 $3$、$\theta_{222}$ $1$；(b) $\mathrm{uw}$-可达数恒 $0$，与 (iv) 一致；(c) 上述 $v$-锁死对全部被 $u$-臂或 $w$-臂的单边穿越搬移救下（neither $=0$），即臂切三型在该批上给出完整单边分派。

(vi) 状态：(i)–(iv) `PROVED`；(v) 门；残余 $=$ "$v$-锁死且 $u$/$w$-臂穿越的合并型不合" 与 "$m=v$ 支的自然臂" 两支，加 $K_{3,3}$ 型需 $\vert A\vert=2$ 的多边搬移；一般 $T_{\rm c}\succeq0$ 仍 `CONJECTURAL`。门：`swap_2134.py`（合法搬移全扫描）、`varm_2133.py`（穿越引理）；旧脚本 `armleg_2134.py` 因未加 $A\cap F=\varnothing$ 判废并已删除。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2133-A')
L7 = L7.replace('最新 R = R2133-A', '最新 R = R2134-A', 1)
clause = ('；R2134-A 给出搬移合法性勘误（$A\\subseteq G\\setminus F$）、方向引理、臂切三型与 $v$-锁死障碍定理（$\\mathrm{uw}$-可达恒 $0$）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2134-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7; t = '\n'.join(lines)
blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n'); nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk: break
    blk = newblk
t = t.replace(A6, blk + A6, 1)

# in-place correction of R2133-A(vi) legality wording
old = '允许把任意 $A\\subseteq G$ 搬到 $F$'
if old in t:
    t = t.replace(old, '允许把 $A\\subseteq G\\setminus F$ 搬到 $F$（保重集所必需）', 1)
else:
    old2 = '允许把任意 $A\\subseteq G$ 搬到 $F$'
    assert old2 not in t
    # fallback: search for the vi marker text
    print('WARN: R2133-A(vi) legality phrase not found; skipped')

# queue rewrite
lines = t.split('\n')
qidx = [i for i, l in enumerate(lines) if l.startswith('（2026-11-02 十三次改写：')]
assert len(qidx) == 1, len(qidx)
NEWQ = ('（2026-11-02 十四次改写：靶 $=$ MTP $=$ $T_{\\rm c}$ 的多元系数非负。坏侧已压到唯一类格 $(1,5)$（R2133-A），'
        '搬移必须是 $G\\setminus F\\to F$ 且只能朝五正格（方向引理，R2134-A）；'
        '臂切三型把单边搬移的成败完全化归为"被切臂 $+$ 该边在 $F$ 中的合并型"：$v$-臂穿越恒成功，$u$/$w$-臂需合并型含对应终端；'
        '$v$-锁死（$v$-臂全为 $F$-内边）时 $\\mathrm{uw}$ 目标不可达（$v$-锁死障碍定理，$\\mathrm{uw}$-可达恒 $0$），此时改走 $u$/$w$-臂。'
        '门：九族坏对 $7945$ 个，合法 $\\vert A\\vert\\le2$ 全部可搬（$K_{3,3}$ $18$ 对需 $\\vert A\\vert=2$），规范规则碰撞仅 $13$ 桶。'
        '已证族：割点零点定理（R2128-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、蜘蛛闭式（R2128-A 副产物）、真类标号多元门五族 $64$ 三元组（R2129-A）。'
        '队列：①对 $13$ 个碰撞桶与 $K_{3,3}$ 型 $\\vert A\\vert=2$ 对做结构分类，给出可证的次选规则；②把臂切三型写成 Hall 条件的"按臂分派"，$m=v$ 支用 $u$/$w$-臂对称处理；③若两轮内不闭合，收束为独立性陈述与已证族清单。）')
lines[qidx[0]] = NEWQ
t = '\n'.join(lines)

TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB): t = tt; break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0, t.count('$$')
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'): t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
