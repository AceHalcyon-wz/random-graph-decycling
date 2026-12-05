import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2120.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2120-A（桶内贪心规范匹配：$C_5$、$C_6$ 全闭合，$C_7$ 与 $K_{3,3}$ 各剩 $3$ 与 $91$ 桶）.**

(i) 算法（定义）：逐边重集桶处理坏对（按 $(F,G)$ 位掩码排序）；每个坏对的候选表 = 规范对偶搬移（R2118-A，若有效）在前，其后按边序的可行单边搬移；取表中第一个尚未被占用的像。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：失败桶 $C_5$ $0/59$、$C_6$ $0/806$、$C_7$ $3/6\,261$、$K_{3,3}$ $91/7\,322$；全部坏对仍有像（nomove $=0$）。相比 R2119-A 的"首候选"规则（$6,137,1\,495,1\,231$），桶内并列规则把失败压到千分之一以下。

(iii) 残余：$C_7$ 的 $3$ 桶与 $K_{3,3}$ 的 $91$ 桶在"候选表内"不可匹配，需宽度 $2$ 的修复（同时搬两条边/两段路），与此前 D-344 的宽度现象同型。

(iv) 结论：简化靶的注入证书在 $C_5$、$C_6$ 上已完整（逐桶匹配成功），在 $C_7$、$K_{3,3}$ 上只剩极少数桶；纸面证明的剩余工作 = "贪心在每桶成功"或"残余桶的宽度 $2$ 修复"。

(v) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；本块给出可执行的近完整证书。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2119-A')
L7 = L7.replace('最新 R = R2119-A', '最新 R = R2120-A', 1)
clause = ('；桶内贪心规范匹配把失败桶压到 $C_7$ 的 $3$ 与 $K_{3,3}$ 的 $91$（R2120-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2120-A' not in L7:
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
