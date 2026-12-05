import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2103.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2103-A（方法学更正 D-348：无约束的"注入"与 $T\succeq0$ 只是平凡等价；有内容的版本须限制在结构移动族，故本弧的失败不断言 $T\succeq0$ 为假）.**

(i) 精确含义：$T\succeq0$ 就是逐边重集的计数不等式 $P(\mu)\ge N(\mu)$，其中 $P$ 为四个正项类的有序对数、$N$ 为 $(5,1)$ 对数。

(ii) 平凡性：若允许**任意**映射，则"坏对集到正对集的单射存在"当且仅当 $N(\mu)\le P(\mu)$——与 $T\succeq0$ 逐字同义。故 R2069-A(iii) 的"$\mathrm{MTP}\iff$ 单射"在无约束读法下是空转的。

(iii) 有内容的版本：要求单射由**结构移动族**生成（搬移 $+$ 臂 $+$ 转置等）。这是**充分**证书，不是必要条件。于是 R2099-A、R2100-A、R2102-A 的匹配失败只说明该族不足，**不能**推出 $T\succeq0$ 为假——与 $Q_3$ 上系数零负的读数相容。

(iv) 方法学结论：后续只有两条路——(甲) 继续扩大结构族并证明其在每个桶上给 Hall 证书；(乙) 放弃注入，直接证计数不等式（环空间和形式、或按边重集的显式计数恒等式）。本弧全部"零违例/零失败"读数都应按此二分法理解。

(v) 口径：三点互异、简单图、权重 $1$；$P$、$N$ 为精确整数计数。

状态：(i)--(iv) 更正与结论；(v) 口径；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2102-A')
L7 = L7.replace('最新 R = R2102-A', '最新 R = R2103-A', 1)
clause = (chr(65307) + '方法学更正 D-348：无约束注入与 $T\\succeq0$ 平凡等价（空转），有内容者须限于结构移动族且只是充分条件——'
          r'本弧匹配失败不断言 $T\succeq0$ 为假（R2103-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2103-A' not in L7:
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
