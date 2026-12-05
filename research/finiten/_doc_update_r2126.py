import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2126.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2126-A（$\theta$ 族：$T_{\rm c}$ 的乘积式与小圈因子字母表；$101$ 个定义域三元组零负）.**

(i) 乘积式（`COMPUTATIONALLY_VERIFIED`，$\theta(a,b,c)$ 为三路并联图，路径长 $a,b,c$）：$\theta(2,2,2)$ 取 $(2,3,4)$ 得 $2t^{2}(3t+1)^{2}(2t^{2}+2t+1)$；$\theta(2,2,3)$ 取 $(0,1,4)$ 得 $t(1+t)(1+2t)^{6}$；$\theta(2,3,3)$ 取 $(0,1,3)$ 得 $t(1+t)(1+2t)^{4}(1+3t+3t^{2})^{2}$；$\theta(3,3,3)$ 取 $(0,1,2)$ 得 $t(1+t)(1+2t)^{2}(1+3t+3t^{2})^{4}$；$\theta(2,2,4)$ 取 $(0,1,5)$ 得 $t^{2}(1+t)^{2}(1+2t)^{6}$。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$\theta(2,2,2),\theta(2,2,3),\theta(2,3,3),\theta(3,3,3),\theta(2,2,4),\theta(2,3,4),\theta(3,3,4)$ 的全部定义域三元组（合计 $101$ 个）$T_{\rm c}$ 逐系数零负。

(iii) 因子字母表：出现的不可约因子只有 $t$、$1+t$、$1+2t$、$1+3t+3t^{2}$、$2t^{2}+2t+1$，即小圈的森林多项式；与 R2109-A 的圈族结果同一字母表，提示"核为单圈或 $\theta$"时 $T_{\rm c}$ 有统一的乘积结构。

(iv) 例外（`COMPUTATIONALLY_VERIFIED`）：$\theta(2,2,3)$ 取 $(2,3,4)$ 得 $t^{2}(64t^{6}+157t^{5}+191t^{4}+132t^{3}+52t^{2}+11t+1)$，余式不可约但系数全正；故乘积式不总落在小圈字母表内，禁作"全 cyclotomic"猜测。

(v) 状态：$\theta$ 族上 $T_{\rm c}$ 已逐例分解（显号），全族 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2125-A')
L7 = L7.replace('最新 R = R2125-A', '最新 R = R2126-A', 1)
clause = ('；$\theta$ 族 $T_{\rm c}$ 的乘积式与小圈字母表（$101$ 个域内三元组零负，R2126-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2126-A' not in L7:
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
