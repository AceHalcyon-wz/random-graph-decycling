import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2069.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))

A6 = '## 6 严格下界机器'
A12 = '## 12 '
assert t0.count(A6) == 1 and t0.count(A12) == 1

BLOCK_HEAD = r"""**R2069-A（$T$ 的两森林注入形：规范形、$ab\succeq n_1e$ 判否 D-339、臂重分配引理、残余 $=$ 每边重集 Hall 匹配）.**

(i) 规范形（`PROVED`）：记精确连通类 $n_1=Z_1,a=Z_{uv},b=Z_{vw},c=Z_{uw},e=Z_5$，$Z=n_1+a+b+c+e$。代入 R2036-A 的分拆形：
$$T=ab+c(Z-e)-e\,n_1=(ab-n_1e)+c(a+b+n_1).$$
故 $T\succeq0$ 精确等价于“两森林缺陷 $ab-n_1e$ 被 $c(a+b+n_1)$ 逐单项控制”。

(ii) 判否 D-339（`FALSE`）：最短的“纯三点对数超模”读法 $ab\succeq n_1e$（即 $Z_{uv}Z_{vw}\succeq Z_1Z_5$）**系数级不成立**——$C_3$（三点 $(0,1,2)$）上负系数 $2$ 项；$C_4,C_5$、菱形、蝴蝶、$K_4,W_4,K_{3,3}$ 共 $9/9$ 例均出负项。故 (i) 中 $c$ 项必须参与相消，不能当作可丢弃的多余正项。

(iii) 两森林注入形（`PROVED` 等价）：$T\succeq0$ 等价于——对每个边重集 $\mu$ 存在单射
$$\{(F,G):F\in n_1,\ G\in 5,\ F\uplus G=\mu\}\longrightarrow\{(F',G'):(\mathrm{cl}F',\mathrm{cl}G')\in\{ab,ba,ac,ca,bc,cb,n_1c\},\ F'\uplus G'=\mu\}.$$
即 $T\succeq0$ 是“坏对到好对的保权单射”存在性，属有限组合问题而非解析估计；与 D-325（拟阵级判否）相容——正性必须用到图结构。

(iv) 臂重分配引理（`PROVED`）：设 $F\in n_1$、$G\in 5$，$m$ 为 $G$ 中 $\{u,v,w\}$ Steiner 树的中心，$A_u$ 为 $u$--$m$ 臂的边集。由 $G$ 为森林，唯一 $u$--$v$ 路 $=A_u\cup A_v$，故
$$G-A_u\in\mathrm{cl}(vw)\ \text{恒成立};\qquad F\cup A_u\ \text{无圈且}\ m\ \text{的}\ F\text{-分量}\in\{C_v,C_w\}\ \Longrightarrow\ \mathrm{cl}(F\cup A_u)\in\{uv,uw\}.$$
于是 $(F\cup A_u,\,G-A_u)$ 是类对 $(uv,vw)$ 或 $(uw,vw)$ 的合法好对；对称地用 $A_w$ 得 $(vw,uv)$ 或 $(uw,uv)$。证明三步：唯一路断开 $u$、$A_u$ 不含 $w$ 故 $w$ 保持分离、$m$ 的 $F$-分量决定合并对。

(v) 覆盖与匹配门（`COMPUTATIONALLY_VERIFIED`）：连同单边转移 $(F+e,G-e)$ 与基交换 $(F-e'+e,G-e+e')$，$8$ 个具名图（$C_3,C_4,C_5,K_4,W_4,K_{3,3}$、蝴蝶、五棱锥）上坏对全有合法移动，且每个边重集桶的 Hall 匹配成功（$K_{3,3}$：$2375/2375$ 桶，坏对 $6624$）；随机 $18$ 例（$n=5$--$7$、$m=7$--$9$）覆盖 $17/18$、匹配 $16/18$。臂重分配单独覆盖 $0$--$100\%$（$n=7,m=9$ 随机例 $4698/5166$）。

(vi) 残余瓶颈（精确刻画）：失败只有两类——(甲) 稀有“锁死对”（$18$ 随机例中 $1$ 例出现 $1$ 个，该图坏对计 $1888$）；(乙) 覆盖全过但某桶 Hall 条件不满足（$1$ 例）。故 $T\succeq0$ 的剩余内容 $=$ 移动图在每个边重集上的 Hall 条件；R2061-A 的解析单调性纸面口与它是同一内容的两种形态。

状态：(i) 规范形；(ii) 判否；(iii) 等价；(iv) 引理（含证明骨架）；(v)(vi) 门与残余刻画；$T\succeq0$ 仍 `CONJECTURAL`（现为有限组合形态），MTP 与主靶不变。(@@NL@@ 行，@@NB@@ B)

"""

REVIEW = r"""**R2069-A 弧审稿结论（两森林注入形与臂重分配引理）.**

学术档次：把 $T\succeq0$ 从“逐边单调性解析引理”改写为“每个边重集上的 Hall 匹配”，并把覆盖面最大的一份用 Steiner 臂的唯一路性质证成无条件引理 (iv)。剩余内容不含解析估计，也不依赖 $t$ 的大小或图类；在 $T\succeq0$ 成立的前提下，这是截至目前最可能通向纸面证明的坐标。
硬伤清单：(1) 臂重分配只在“$m$ 的 $F$-分量非额外且 $F\cup A_u$ 无圈”时可用，两种失效都真实出现（臂单独覆盖率可为 $0$）；(2) Hall 条件只有有限门（$8+18$ 例），无一般论证，已见 $2/18$ 例失败；(3) (iii) 的等价按多重集计数，纸面化须显式声明 $F,G$ 共用边的语义；(4) 与 (ii) 的判否相邻：任何省略 $c$ 项的简写立刻为假。
升档路径：先证“锁死对”的结构定理（候选形态：$G$ 为 $u$--$v$--$w$ 极长路且 $F$ 只含不在 $G$ 上的短边），再用 $u\leftrightarrow w$ 对称（R1901-A）与 $2$-连通归约（R1994-A）把一般情形化到 $2$-连通核；若 Hall 条件在核上可写成“每个桶的好对计数 $\ge$ 坏对计数”的显式不等式，则可与 R1978-A 的 $\tau\succeq0$ 三分解合并。

"""

U = r'唯一纸面口终形 $\partial_{t_e}T\succeq0$（$T$ 逐边单调；门 $5$ 图零违例；R2061-A'


def fix_line7(L):
    unit = '；' + U + '）'
    assert L.count(unit) == 6, L.count(unit)
    L2 = L.replace(unit, '')
    assert L2.count('唯一纸面口终形') == 1
    assert L2.count('随机档门 $15$ 例（R2062-A）') == 1
    L2 = re.sub(r'^最新 R = R\d+-A', '最新 R = R2069-A', L2, count=1)
    add = (r'；$T$ 的两森林注入形 $=(ab-n_1e)+c(a+b+n_1)$（PROVED）、$ab\succeq n_1e$ 判否 D-339、'
           r'臂重分配引理（PROVED）与残余 $=$ 每边重集 Hall 匹配（$8$ 具名图全过、随机 $16/18$；R2069-A）')
    key = '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A'
    if add not in L2:
        assert L2.count(key) == 1, 'insert key not unique'
        L2 = L2.replace(key, add[1:] + '；' + key, 1)
    return L2


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


# stage 1: R block + review + line7 fix, stats placeholder
lines = t0.split('\n')
lines[6] = fix_line7(lines[6])
t = '\n'.join(lines)
assert t.count('文档统计：3255 行 / 763291 B。') == 1
t = t.replace('文档统计：3255 行 / 763291 B。', '文档统计：@@TL@@ 行 / @@TB@@ B。')
t = t.replace(A6, '@@BLK@@' + A6, 1).replace(A12, REVIEW + A12, 1)

blk = BLOCK_HEAD.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK_HEAD.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk:
        break
    blk = newblk
t2 = t.replace('@@BLK@@', blk)
TL, TB = comp(t2)
for _ in range(8):
    tt = t2.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB):
        t2 = tt
        break
    TL, TB = N2, B2
t2 = t2.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t2
assert t2.count('$$') % 2 == 0
assert '\r' not in t2 and '|' not in t2
open(P, 'w', encoding='utf-8', newline='\n').write(t2)
L1, B1 = comp(t2)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
