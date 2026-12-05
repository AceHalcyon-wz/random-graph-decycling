import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2122.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2122-A（深度 $3$ 使 $K_{3,3}$ 全闭合；四族逐桶证书完整，深度阶梯 $1/1/2/3$）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：$K_{3,3}$ 的失败桶随深度递减 $91\to14\to0$（深度 $1,2,3$；桶数 $7\,322$）。故简化靶在 $K_{3,3}$ 上亦逐桶匹配成功。

(ii) 阶梯汇总：$C_5$、$C_6$ 深度 $1$ 即 $0$；$C_7$ 深度 $2$ 归零；$K_{3,3}$ 深度 $3$ 归零。深度随图的稠密/正则程度递增，是真实结构参数而非实现细节。

(iii) 推论（条件性 `PROVED`）：$C_5$、$C_6$、$C_7$、$K_{3,3}$ 的全部定义域三元组上 $T_{\rm c}\succeq0$（逐桶单射证书）；与 R2109-A 的圈族闭式互为独立验证。

(iv) 纸面口终形：$T_{\rm c}\succeq0$ 的一般证明 = ① 深度一致上界（猜想：不超过桶内最大拥挤度或 $\max\deg$ 的常数倍）；② 桶内贪心成功的判定（等价于该桶候选二分图无收缩阻塞集）；③ 与 R2115-A 的割点分解合并覆盖非素块。

(v) 状态：$T_{\rm c}\succeq0$ 在 $C_5$--$C_7$、$K_{3,3}$ 上由证书 `PROVED`，一般图 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
REV = (r"**审稿结论（R2117--R2122 弧；对象：分离坐标、规范对偶搬移、贪心深度阶梯）.** "
       r"学术档次：换到分离坐标后注入问题缩为六好二坏，并给出可执行的规范规则与深度阶梯；$C_5$--$C_7$、$K_{3,3}$ 上逐桶证书完整，"
       r"这是目前最接近纸面证明的形态，仍属技术性推进。" + "\n\n"
       r"硬伤清单：(1) 所需深度随图族递增（$1/1/2/3$），无一致上界；(2) 桶内贪心无纸面正确性证明；"
       r"(3) 证书只覆盖小图，未触及稠密档；(4) $A_e$ 的素块内含终端情形仍空；(5) 全部为机器证书，非显式闭式。" + "\n\n"
       r"升档路径：(a) 定深度上界（如不超过桶内最大拥挤度）；(b) 证桶内贪心成功（等价于候选二分图无阻塞集）；"
       r"(c) 与 R2115-A 的割点分解合并以覆盖非素块。" + "\n\n")

def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2121-A')
L7 = L7.replace('最新 R = R2121-A', '最新 R = R2122-A', 1)
clause = ('；深度 $3$ 使 $K_{3,3}$ 全闭合，四族逐桶证书完整，深度阶梯 $1/1/2/3$（R2122-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2122-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7; t = '\n'.join(lines)
# review before the R2115 review anchor
ANCH = '**审稿结论（R2115--R2116 弧；对象：割点分解定理与 D-355 自我勘误）.**'
assert t.count(ANCH) == 1
t = t.replace(ANCH, REV + ANCH, 1)
blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n'); nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
    if newblk == blk: break
    blk = newblk
t = t.replace(A6, blk + A6, 1)
TL, TB = comp(t)
for _ in range(8):
    tt = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
    N2, B2 = comp(tt)
    if (N2, B2) == (TL, TB): t = tt; break
    TL, TB = N2, B2
t = t.replace('@@TL@@', str(TL)).replace('@@TB@@', str(TB))
assert '@@' not in t
assert t.count('$$') % 2 == 0
assert '\r' not in t and '|' not in t
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'): t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
