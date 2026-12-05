import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-02_pre_r2135.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2135-A（真类标号下的多元 MTP 门重建：十族 $90$ 三元组零负；两脚本判废注记）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：用 D-349 修正后的正确类标号（$u\sim v$ 且 $v\sim w$ 判 $5$，三点两两不连通判 $1$）重建多元 MTP 门。做法：枚举全部森林，把 $Z,R^{uv},R^{vw},R^{uw},R^{uvw}$ 写成边权多元多项式（单项 $=$ 边集），按连接形 $T_{\rm c}=R^{uv}R^{vw}+ZR^{uw}-2ZR^{uvw}$ 做精确整系数乘法，逐单项检查符号。覆盖 $K_4,W_4,K_{3,3}$、三棱柱、$C_6,K_5-e,K_{2,3},W_5$ 各取 $6$ 个互异三元组，加随机 $n=6,7$（$m=n+1$ 到 $\min(n+4,11)$）共 $14$ 张图每张三例，合计 $90$ 个三元组：**零负单项，最小系数 $0$**（多处取等，与 R2073-A 的桶级紧性一致）。

(ii) 意义：R2106-A(i) 作废了 R2072-A/R2079-A/R2105-A 等旧多元门（倒置标号），此后正确标号的门只有 R2129-A 的 $64$ 个三元组。本块把它扩到 $90$ 个（含随机图与 $n=6,7$ 多层），是 MTP 实证基础的当前最宽一批。

(iii) 脚本判废（工程）：`transfer_2133.py` 与 `canon_2133.py` 的搬移扫描未加 $A\cap F=\varnothing$，其读数只在"合法化后不变"的范围内有效（R2134-A(i) 已重跑核对）；合法搬移的权威脚本为 `swap_2134.py`。本块的门脚本 `mtpgate_2135.py` 只做多项式乘法与符号检查，不涉及搬移。

(iv) 状态：门 `COMPUTATIONALLY_VERIFIED`；一般 MTP 仍 `CONJECTURAL`；主靶与纸面口不变（R2134-A(vi)）。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2134-A')
L7 = L7.replace('最新 R = R2134-A', '最新 R = R2135-A', 1)
clause = ('；R2135-A 以正确类标号重建多元 MTP 门（十族 $90$ 三元组零负、最小系数 $0$），补齐 D-349 作废后的实证缺口')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2135-A' not in L7:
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

REVIEW = r"""**审稿结论（R2133-A 与 R2134-A 弧；对象：轨道恒等式、单负格、臂切三型、$v$-锁死障碍、多元门重建）.** 学术档次：轨道恒等式是真恒等式，把 MTP 的坏侧压到唯一类格 $(1,5)$；$v$-锁死障碍定理与臂切三型给出"为什么这类搬移必然失败"的短证明，方向引理则说明正贡献只能单向流动。三者合起来把纸面口写成"三臂合并型 + 多边搬移"的组合问题，按期刊标准仍属技术性推进，但已是该注入线路最干净的形态。硬伤：(1) 对角项依赖森林专有的 $N_F=X_FY_F$，拟阵级不可照搬（与 D-325 相容）；(2) 多元正相关的具体指向须与 arXiv:2610.00549 的高 fugacity 结论对齐，不得写成新发现；(3) 规范规则碰撞 $13$ 桶与 $K_{3,3}$ 型 $\vert A\vert=2$ 对仍是计算读数，未见有限性证明；(4) 松紧比趋于 $1$，加松弛的证明必败。升档路径：(a) 对 $13$ 个碰撞桶做结构分类并给出可证次选规则；(b) 用臂切三型做按臂分派的 Hall 证明；(c) 得手即 $T_{\rm c}\succeq0$，MTP 与 $(BL)$ 全线闭合。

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
