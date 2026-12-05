import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2100.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2100-A（正确口径下宽度 $2$ 只修复 $Q_3$ 的 $26/31$ 个失败桶——移动族框架在 $Q_3$ 上不闭合；系数级 $T\succeq0$ 不变）.**

(i) 门（`COMPUTATIONALLY_VERIFIED`）：把 R2099-A 的失败桶改用宽度 $2$（一次搬 $2$ 条边 $+$ 转置 $+$ 四类臂）重跑：$26/31$ 修复，**余 $5$ 桶仍失败**。故"搬移 $+$ 臂 $+$ 转置"族（宽度 $\le2$）在 $Q_3$ 上**不构成** Hall 证书。

(ii) 汇总（正确口径，宽度 $1$/$2$）：$C_7$、$K_4$、$W_4$、$K_{3,3}$ 于宽度 $1$ 即零失败；$Q_3$ 宽 $1$ 失败 $31$、宽 $2$ 失败 $5$。

(iii) 读法：这是本弧第二次遇到"系数级成立但注入族不足"（第一次是 D-344）。两次都出现在 $3$-正则顶点传递图 $Q_3$ 上，提示"移动族"路线在立方体一类图上有结构性缺口；而 $T\succeq0$ 在该图上由 $40\,501$ 个边重集的零负扫描直接支持。

(iv) 口径：坏对 $(F\in1,G\in5)$；$\mathrm{GOOD}=\{(vw,uv),(uv,uw),(vw,uw),(1,uw)\}$；像可取转置；Hall 为桶级精确匹配；三点互异、简单图、权重 $1$。

状态：(i)(ii) 门；(iii)(iv) 读法与口径；$T\succeq0$ 仍 `CONJECTURAL`（注入侧在 $Q_3$ 上缺口 $5$ 桶），主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2099-A')
L7 = L7.replace('最新 R = R2099-A', '最新 R = R2100-A', 1)
clause = (chr(65307) + '宽度 $2$ 只修复 $Q_3$ 的 $26/31$ 失败桶（余 $5$）——移动族框架在 $Q_3$ 上不闭合，'
          r'系数级 $T\succeq0$ 不变（R2100-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2100-A' not in L7:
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
