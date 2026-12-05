import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2132.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2132-A（判否 D-359：$2$-和的二次型三项不可逐项定号；交叉项是障碍）.**

(i) 判否（`COMPUTATIONALLY_VERIFIED`）：把 R2131-A 的类律代入 $T_{\rm c}$，得 $T_{\rm c}(H)=Z_2^{2}Q(c_1)+Z_2X_2B(c_1,W-c_1)+X_2^{2}Q(W-c_1)$（$Q$ 为类向量上的二次型，$B$ 为其极化形式）。在 $C_4$ 的四个域内配置上：$Q(c_1)\succeq0$ 恒成立（零点定理的两个配置取等）、$Q(W-c_1)\succeq0$ 恒成立，但 $B(c_1,W-c_1)$ 在 $4$ 个配置中有 $2$ 个含负系数。

(ii) 意义：$2$-和方向的障碍与 R2110-A 的删缩 $\mathrm{CROSS}$ 同型——**交叉项**不能逐项定号，需要一个把交叉项与两侧联合起来的论证；单个二次型的逐项正性不足。

(iii) 与 D-358 的关系：$C_4$ 上 $T_{\rm c}$ 本身非负（圈族闭式），故这里是"分解不逐项正"而非"$T_{\rm c}$ 不正"；与 R2110-A 的情形完全平行（那里的两片 $(ab-n_1e)$ 与 $c(a+b+n_1)$ 也是逐项一正一负）。

(iv) 状态：类律 `PROVED`（R2131-A）；二次型逐项定号 `FALSE`（本块）；联合定号 `OPEN`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2131-A')
L7 = L7.replace('最新 R = R2131-A', '最新 R = R2132-A', 1)
clause = ('；判否 D-359：$2$-和二次型交叉项可负，须联合定号（R2132-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2132-A' not in L7:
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
