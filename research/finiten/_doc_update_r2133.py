import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2133.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2133-A（对称轨道恒等式：单负格 $(1,5)$；协方差形与连接事件正相关判否 D-360；$v$-臂穿越搬移引理）.**

(i) 轨道恒等式（`PROVED`）：设 $F,G$ 取遍 $H$ 的森林，$X_F=\mathbf 1[u\sim v]$、$Y_F=\mathbf 1[v\sim w]$、$W_F=\mathbf 1[u\sim w]$、$N_F=\mathbf 1[u\sim v\sim w]$（森林中恒有 $N_F=X_FY_F$，因 $u\sim v$ 且 $v\sim w$ 蕴含三点同分量）。则
$$T_{\rm c}=\sum_{F}(W_F-N_F)\,x^{2F}+\sum_{\{F,G\},\,F\ne G}\big(X_FY_G+X_GY_F+W_F+W_G-2N_F-2N_G\big)\,x^{F}x^{G}.$$
证明：把 R2034-A(iii) 的 $\Delta_3/Z^2=\mathbb E[X]\mathbb E[Y]+\mathbb E[C]-2\mathbb E[XY]$ 按有序森林对展开，再把 $\{F,G\}$ 与 $\{G,F\}$ 合并（对称化和），对角项用 $N_F=X_FY_F$。

(ii) 单格定理（`PROVED`）：上式按无序类对的核值只有六种非零：$(uw,uw)$ 给 $2$；$(uv,vw)$、$(1,uw)$、$(uv,uw)$、$(vw,uw)$ 各给 $1$；$(1,5)$ 给 $-1$；其余九格（含 $(5,uv)$、$(5,vw)$、$(5,uw)$、$(5,5)$ 四格）为 $0$。于是
$$T_{\rm c}\succeq0\iff \forall\,\mu:\ \#\{(F,G):F\in1,\ G\in5,\ F\uplus G=\mu\}\le W(\mu),$$
其中 $W(\mu)$ 是上述五格（权 $2$ 一格、权 $1$ 四格）在重集 $\mu$ 上的带权计数和。这把 R2069-A(iii) 的"好类对表"精确化为**单坏格**，并指出 $(5,uv)$ 等四格虽"看似好"而权为零，不能作注入目标。

(iii) 协方差形（恒等重写）：记 $q_{xy}=R^{xy}/Z$、$p_\pi=Z_\pi/Z$，则 $T_{\rm c}/Z^2=q_{uv}q_{vw}+p_{uw}-p_5$，即
$$T_{\rm c}\succeq0\iff \mathrm{Cov}\big(\mathbf 1[u\sim v],\mathbf 1[v\sim w]\big)\le p_{uw},$$
即"两连接事件的相关超出量不超过恰 $uw$ 类质量"。门：八族乘 $t\in\{1/2,1,2,3\}$ 逐有理数精确相等。

(iv) 判否 D-360（`COMPUTATIONALLY_VERIFIED`）：自然读法"连接事件负相关" $q_{uv}q_{vw}\ge p_5$ 为假——八族全部为正相关（$C_3$ 在 $t=1$ 给 $16/49<3/7$）。这与 arXiv:2610.00549 的高 fugacity 连通事件正相关同向，故 (iii) 的界不能用符号型论证，且**任何加松弛的证明必败**：松紧比 $p_{uw}/(p_5-q_{uv}q_{vw})$ 在八族上仅约 $1.05$–$2.09$（最小为菱形在 $t=3$ 的 $161/153$）。

(v) $v$-臂穿越引理（`PROVED`）：设 $F\in1$、$G\in5$，$m$ 为 $u,v,w$ 在 $G$ 中 Steiner 树的中位点且 $m\ne v$。若 $v$-臂（$m$ 到 $v$ 的唯一路）上有一条边 $e$ 的两端落在不同 $F$-分量，则 $F+e$ 为森林、$\mathrm{cl}(G-e)=uw$，从而 $(F+e,\,G-e)$ 落在 (ii) 的权 $1$ 好格上。证明：$G$ 为森林，去掉 $v$-臂上一条边使 $v$ 与 $m$ 断开而 $u\sim w$ 经 $u$-臂与 $w$-臂保留（$uw$ 类，且无旁路，故 $v$ 不再连通两点）；$F$ 为类 $1$ 时加一条边至多合并两个分量，故 $\mathrm{cl}(F+e)\in\{1,uv,vw,uw\}$。剩余障碍只有两支：$m=v$，或 $v$-臂全部边是 $F$-内边（"$v$-锁死"）。门：九族 $6716$ 个穿越测试零违例；$v$-锁死对 $K_{3,3}$ $132/6624$、$W_4$ $25/1062$。

(vi) 搬移与规范规则（`COMPUTATIONALLY_VERIFIED`）：允许把任意 $A\subseteq G$ 搬到 $F$，八族每个坏对都有 $\vert A\vert\le2$ 的好搬移（$K_{3,3}$ 的 $6624$ 对中 $18$ 对待 $\vert A\vert=2$，其余全部 $\vert A\vert=1$）。规范规则（最小 $\vert A\vert$，再取字典序最小）在轨道级注入只失败 $13$ 桶（$K_{3,3}$ $12$ 桶、$W_4$ $1$ 桶，均溢出 $1$），远低于 R1199 记录的旧规则碰撞率；失败桶的次选规则是当前最窄的纸面口。

(vii) 状态：(i)(ii)(v) `PROVED`；(iii) 恒等重写；(iv) 判否；一般 $T_{\rm c}\succeq0$ 仍 `CONJECTURAL`，纸面口 $=$ (ii) 的桶级匹配 $=$ (v) 的 $v$-锁死对与 $m=v$ 两支。门：`verify_2133.py`（十族恒等式与协方差形）、`varm_2133.py`（穿越引理）、`transfer_2133.py`（搬移存在性）、`canon_2133.py`（规范规则注入计数）。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2132-A')
L7 = L7.replace('最新 R = R2132-A', '最新 R = R2133-A', 1)
clause = ('；R2133-A 的对称轨道恒等式把 $T_{\\rm c}$ 的核化为单负格 $(1,5)$、纸面口精确化为桶级匹配，判否 D-360（连接事件正相关；$T_{\\rm c}/Z^2=p_{uw}-\\mathrm{Cov}$），$v$-臂穿越引理 `PROVED`（$6716$ 穿越零违例、$v$-锁死为唯一局部障碍）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2133-A' not in L7:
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

# ---- queue rewrite (section 10.5) ----
lines = t.split('\n')
qidx = [i for i, l in enumerate(lines) if l.startswith('（2026-11-02 十二次改写：')]
assert len(qidx) == 1, len(qidx)
i = qidx[0]
NEWQ = ('（2026-11-02 十三次改写：靶 $=$ MTP $=$ $T_{\\rm c}$ 的多元系数非负。R2133-A 把坏侧压到唯一类格 $(1,5)$：'
        '对称轨道恒等式给出逐格核值 $2/1/1/1/1/0/-1$，故 $T_{\\rm c}\\succeq0\\iff$ 每个边重集上"$1$-类乘 $5$-类"的不动点数不超过五个正格的带权和；'
        '协方差形 $T_{\\rm c}/Z^2=p_{uw}-\\mathrm{Cov}(\\mathbf 1[u\\sim v],\\mathbf 1[v\\sim w])$ 表明自然读法"连接事件负相关"为假（D-360，八族全正相关，与 arXiv:2610.00549 的高 fugacity 读数同向），'
        '且松紧比仅约 $1.05$–$2.09$，加松弛必败。$v$-臂穿越引理 `PROVED`：$m\\ne v$ 时 $v$-臂上任何跨 $F$-分量的边都给出权 $1$ 好对，故局部障碍只剩"$v$-锁死"与"$m=v"两支（$6716$ 穿越零违例）。'
        '已证族：割点零点定理（R2128-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、蜘蛛闭式（R2128-A 副产物）、真类标号多元门五族 $64$ 三元组（R2129-A）。'
        '队列：①对规范规则仅剩的 $13$ 个溢出桶（$K_{3,3}$ $12$、$W_4$ $1$）做结构分类，给出可证的次选规则；②把 $v$-臂引理与 $u$/$w$-臂版本合成 Hall 条件的分情形证明（$m=v$ 支用"$F$-分量合并类"分派）；③若两轮内不闭合，收束为独立性陈述与已证族清单。）')
lines[i] = NEWQ
t = '\n'.join(lines)

# ---- section 11.6 review block ----
REVIEW = r"""**审稿结论（R2133-A 弧；对象：对称轨道恒等式、单负格定理、$v$-臂穿越引理、D-360）.** 学术档次：轨道恒等式是真恒等式，且把 MTP 的坏侧压到唯一类格 $(1,5)$——这是自 R2069-A 以来对注入问题最干净的形态，配合 $v$-臂穿越引理（短证明、可机器复核）把局部障碍精确隔离为"$v$-锁死"或"$m=v"两支。按期刊标准：恒等式加局部机制仍属技术性推进，不足以单独支撑 P1a（MTP 本身仍是公开猜想）。硬伤清单：(1) 对角项依赖 $N_F=X_FY_F$，这是森林专有事实，拟阵级不能照搬（与 D-325 相容）；(2) (iv) 的正相关与 arXiv:2610.00549 的高 fugacity 结论同向，不得写成新发现，只能作"符号路线判否"；(3) (vi) 的规范规则碰撞 $13$ 桶是计算读数，未见有限性证明；(4) 松紧比趋于 $1$ 意味着任何"加松弛"的证明必败，正文须显式写明。升档路径：(a) 对 $13$ 个溢出桶做结构分类并给出可证次选规则；(b) 把 $v$-臂引理与 $u$/$w$-臂版本合成 Hall 条件的分情形证明；(c) 若 (b) 成立即得 $T_{\rm c}\succeq0$，MTP 与 $(BL)$ 全线随之闭合。

"""
lines = t.split('\n')
hidx = [i for i, l in enumerate(lines) if l.startswith('## 12 ')]
assert len(hidx) == 1, len(hidx)
lines[hidx[0]:hidx[0]] = REVIEW.split('\n')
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
