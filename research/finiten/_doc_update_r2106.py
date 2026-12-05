import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2106.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK = r"""**R2106-A（勘误 D-349/D-350：类标号倒置与四形/连接形不一致；MTP 系数级靶修正为 $T_{\rm c}\succeq0$，并给出 $v$-臂单边搬移引理）.**

(i) D-349（`FALSE`，实现勘误）：`rep_2071.py` 的 `clsmask` 把两类标签倒置——它在 $u,v,w$ 同分量时返回 `'5'`、在三分量时返回 `'1'`（其余三类正确）。故凡用它且按"$1$ 全连通、$5$ 全分离"记账的读数作废：R2036-A 的分拆形、R2069-A 的规范形与两森林注入形、R2072-A/R2079-A/R2081-A/R2085-A/R2086-A/R2105-A 的零负门（其实际对象是 (iii) 的 $T_{\rm c}$）、R2101-A/R2104-A 及 R2069--R2102 的覆盖、Hall、$\rho$ 全部读数。`strict.py` 的 $\mathrm{GOOD\_STRICT}$ 与 $\mathrm{BAD}$ 亦因此配错像集。

(ii) 口径重钉（`PROVED`）：$1$ 全连通，$uv,uw,vw$ 恰一对连通，$5$ 全分离，$Z=n+a+b+c+e$。R2069-A 所写 $T_{\rm s}=ab+ac+bc+nc-ne$（$n=Z_1$，$e=Z_5$）**为假**：$Q_3$ 取 $(0,1,6)$ 时 $[t^4]T_{\rm s}=-2$、$[t^5]=-34$、$[t^6]=-256$；$W_4$ 取 $(0,1,2)$ 时 $[t^3]=-1$、$[t^4]=-7$。

(iii) D-350（`FALSE`）：R2034-A(i) 的四形 $b_eb_f-ac=ab-n(c+e)$ 与 R2034-A(ii)(iii) 的连接形 $R^{uv}R^{vw}+ZR^{uw}-2ZD$ 不相等，差 $Zc$；且四形在定义域内取负：$H=C_5$、$(u,v,w)=(0,2,4)$ 时 $n=t^4$，$a=b=t^2+2t^3$，$c=t+4t^2+4t^3$，$e=1+4t+4t^2$，四形 $=-2t^3-14t^4-37t^5-48t^6-20t^7$。故 MTP 的系数级靶只能取连接形
$$T_{\rm c}:=R^{uv}R^{vw}+ZR^{uw}-2ZD=ab+ac+bc+c^2+ce-ne=ab+c\,(Z-n)-ne .$$

(iv) 门（`COMPUTATIONALLY_VERIFIED`，真类标号，子集 DP 与暴力枚举双路）：$T_{\rm c}$ 与 $T_{\rm c}+c^2$ 逐系数零负——$n\le5$ 全部 $1024$ 图全部三元组（$10\,504$ 例），随机 $n=6,7,8$（$400+150+60$ 图，$16\,610$ 例），具名图 $C_3$--$C_7$、$K_4$、$K_5$、$W_4$、$K_{3,3}$、$K_{4,4}$、$C_3\times K_2$、$Q_3$（$56$ 三元组）、Petersen（$120$ 三元组）之全部三元组。

(v) 引理（`PROVED`，$v$-臂单边搬移）：设 $(F,G)$ 为森林对，${\rm cl}F=1$，${\rm cl}G=5$；$m$ 为 $F$ 上 $\{u,v,w\}$ 的真中心，$A_v$ 为 $v$--$m$ 臂；取 $f\in A_v$ 且 $f$ 两端在 $G$ 中分属不同分量。则 $(F-f,\,G+f)$ 仍是同一边重集桶内的森林对，类对为 $(uw,X)$，$X\in\{uv,vw,5\}$；三个格 $(uw,uv)$、$(uw,vw)$、$(uw,5)$ 全在 $T_{\rm c}$ 的允许集
$$\mathrm{GOOD}=\{(uv,vw),(uv,uw),(vw,uw),(uw,uv),(uw,vw),(uw,uw),(uw,5)\}$$
内。证明：$F$ 为森林故 $v$--$m$ 路唯一，删 $f$ 即分离 $v$ 且保留 $u\sim w$（$u,w$ 两臂不含 $f$）；$G$ 为森林故加单边成圈当且仅当两端已连通；$G$ 的三终端三分类加一边最多合并两个分量。

(vi) 残余（`OPEN`）：(v) 的补集恰为"$A_v$ 整体落在 $G$ 的 $v$-分量内"。此时须改用 $u$-臂或 $w$-臂的跨分量边：删 $u$-臂边得类 $vw$、只许像格 $(vw,uw)$；删 $w$-臂边得类 $uv$、许像格 $(uv,vw)$ 与 $(uv,uw)$。这是修正后唯一的纸面口。

状态：(i)--(v) 为勘误与证明；(vi) 为残余；$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`，MTP 的系数级读法以此式为准。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2105-A')
L7 = L7.replace('最新 R = R2105-A', '最新 R = R2106-A', 1)
clause = ('；主靶系数级读法勘误 D-349/D-350：类标号倒置、四形与连接形不一致，$T_{\\rm c}=ab+c(Z-n)-ne$ 为唯一可用靶，'
          r'$v$-臂单边搬移引理已证（R2106-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2106-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause[1:] + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

# ---- queue rewrite in 10.5 ----
qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-10-31 四次改写：主靶')]
assert len(qlines) == 1, qlines
NEWQ = (r"（2026-11-01 五次改写：主靶 $=$ $\mathrm{MTP}\iff T_{\rm c}\succeq0$，"
        r"$T_{\rm c}=ab+c(Z-n)-ne$；R2069-A 的 $ab+ac+bc+nc-ne$ 与 R2034-A(i) 的四形均已判假（D-349/D-350）。"
        r"队列：① 用修正像集 $\mathrm{GOOD}$ 与真类标号重跑 Hall，只统计定义域（$uv,vw\notin E$）三元组；"
        r"② 证 $v$-臂单边搬移的**单射性**（桶内碰撞须用最靠 $v$ 的跨分量边作规范选择）并处理残余"
        r"（$A_v\subseteq{\rm comp}_G(v)$，改用 $u$/$w$-臂的受限像格）；"
        r"③ 若两轮内不闭合，按 §12.6 丙路径收束。）")
tl = t.split('\n')
tl[qlines[0]] = NEWQ
t = '\n'.join(tl)

# ---- 11.6 review ----
A12 = '## 12 当前状态与决策图（下一段）'
if A12 not in t:
    cands = [l for l in t.split('\n') if l.startswith('## 12')]
    assert len(cands) == 1, cands
    A12 = cands[0]
assert t.count(A12) == 1
REVIEW = (r"**审稿结论（R2106 弧：D-349/D-350 勘误、$T_{\rm c}$ 修正、$v$-臂引理）.** "
          r"学术档次：勘误本身不是定理；$v$-臂单边搬移引理是一个干净的局部机制，配合 $T_{\rm c}$ 的规范化把可行像集从 $4$ 格扩到 $7$ 格，"
          r"属结构性收窄，按期刊标准仍为技术性进展，不足以单独发表。" + "\n\n"
          r"硬伤清单：(1) $T_{\rm c}\succeq0$ 未证；(2) 引理只覆盖“$A_v$ 有跨分量边”的情形，残余 $A_v\subseteq{\rm comp}_G(v)$ 未处理；"
          r"(3) 单射性未证（引理是逐对动机，不是匹配证书）；(4) 修正后 Hall 门只在小图与圈族上确认，稠密域读数未重跑；"
          r"(5) D-349 使 R2069--R2105 的全部定量结论作废，相关段落须按本块重读。" + "\n\n"
          r"升档路径：(a) 证单射性（规范选择 + 碰撞分析）；(b) 残余用 $u$/$w$-臂的两格像集处理或在 $G$ 侧作单边换边；"
          r"(c) 若两轮内不闭合，按 §12.6 丙路径收束并把 $T_{\rm c}\succeq0$ 作为独立开问题陈述。" + "\n\n")
REVIEW = REVIEW.replace('"$A_v$ 有跨分量边"', '“$A_v$ 有跨分量边”')
t = t.replace(A12, REVIEW + A12, 1)

# ---- block insertion ----
blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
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
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'):
    t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block lines', blk.count('\n'), 'bytes', len(blk.encode('utf-8')))
