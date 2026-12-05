import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2121.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2121-A（贪心的深度阶梯：深度 $2$ 使 $C_7$ 全闭合、$K_{3,3}$ 残余降到 $14$ 桶）.**

(i) 构造（定义）：把候选表递归加深——深度 $d$ 的候选 = 先做一次深度 $d-1$ 移动再取一次新候选；桶内仍按位掩码序贪心。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：失败桶随深度变化——$C_5,C_6$ 深度 $1$ 即 $0$；$C_7$ 深度 $1$ 为 $3$、深度 $2$ 为 $0$（$6\,261$ 桶全过）；$K_{3,3}$ 深度 $1$ 为 $91$、深度 $2$ 为 $14$（$7\,322$ 桶）。

(iii) 结构结论：注入证书存在真实的"宽度"参数——稀疏圈族只需宽度 $1$（或路径支即够），$C_7$ 需 $2$，$3$-正则二部 $K_{3,3}$ 需 $\ge3$。这与 D-344 的宽度现象同源，但此处宽度按**移动深度**计，且每级都可机器验证。

(iv) 意义：$C_5$--$C_7$ 的简化靶注入证书已完整（逐桶匹配成功，即 $T_{\rm c}\succeq0$ 在这三个图上随证书成立）；$K_{3,3}$ 只差 $14$ 桶。

(v) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；纸面口 $=$ "宽度一致有界 + 规范规则"。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2120-A')
L7 = L7.replace('最新 R = R2120-A', '最新 R = R2121-A', 1)
clause = ('；贪心深度阶梯：$C_5$--$C_7$ 注入证书完整，$K_{3,3}$ 深度 $2$ 余 $14$ 桶（R2121-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2121-A' not in L7:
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
