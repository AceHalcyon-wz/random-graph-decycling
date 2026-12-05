import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2127.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2127-A（$\theta$ 族固定终端配置的显式分解：首因子恒为 $t(1+t)$、余式恒 $1$；字母表新增 $1+2t+2t^{2}$）.**

(i) 显式分解（`COMPUTATIONALLY_VERIFIED`；终端取"两极点 $+$ 第 $1$ 条路首个内点"，记 $\theta(a,b,c)$ 为路径长）：
$(2,2,3):\ t(1+t)(1+2t)^{2}(1+3t+3t^{2})^{2}$；
$(2,3,3):\ t(1+t)(1+3t+3t^{2})^{4}$；
$(3,3,3):\ t(1+t)(1+2t)^{2}(1+3t+3t^{2})^{4}$；
$(3,3,4):\ t(1+t)(1+2t)^{4}(1+3t+3t^{2})^{2}(1+2t+2t^{2})^{2}$；
$(3,4,4):\ t(1+t)(1+2t)^{6}(1+2t+2t^{2})^{4}$；
$(4,4,4):\ t(1+t)(1+2t)^{4}(1+3t+3t^{2})^{2}(1+2t+2t^{2})^{4}$；
$(2,2,4):\ t(1+t)(1+2t)^{4}(1+2t+2t^{2})^{2}$；
$(2,4,4):\ t(1+t)(1+2t)^{4}(1+2t+2t^{2})^{4}$。

(ii) 结构观察：八例首因子恒为 $t(1+t)$，余式恒 $1$，故都是显号证明；因子字母表新增 $1+2t+2t^{2}$——它不是任何小圈的森林多项式，说明 $\theta$ 族的字母表严格大于圈族（R2109-A）的字母表。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：上述八例均逐系数非负（由分解直接读出）；与 R2126-A 的 $101$ 个域内三元组门互补。

(iv) 状态：这些 $\theta$ 实例 `PROVED`；$\theta$ 全族与一般图 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2126-A')
L7 = L7.replace('最新 R = R2126-A', '最新 R = R2127-A', 1)
clause = ('；$\theta$ 族固定终端配置显号分解，首因子恒 $t(1+t)$、字母表新增 $1+2t+2t^{2}$（R2127-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2127-A' not in L7:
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
