import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2116.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2116-A（勘误 D-355：四形即连接形，MTP 靶就是 $T_{\rm c}$；新闭式 $T_{\rm c}=Z_{u\nsim v}Z_{v\nsim w}-Z_5Z$ 的分离事件读法）.**

(i) 勘误（`PROVED`）：R2012-A 的 $\Delta_{ef}=Z_{G/e}Z_{G/f}-Z_GZ_{G/ef}$ 中，$b_e=Z_{(G/e)-f}$ 的正确类表达是 $t\,Z_{u\nsim v}(H)$（"$u,v$ 不连通"的森林权和），不是 $M_{uv}=Z_{u\sim v}$。据此
$$\Delta_{ef}=Z_{u\nsim v}(H)\,Z_{v\nsim w}(H)-Z_5(H)\,Z(H)=ab+ac+bc+c^{2}+ce-ne=T_{\rm c},$$
即四形与连接形恒等（代数恒等，另以随机边权 $12/12$ 数值核对）。故 R2106-A(iii) 的"两者差 $Zc$"与"C5 定义域反例"作废，它们针对错误的中间式 $ab-n(c+e)$；**D-350 撤回**。

(ii) 新读法（`PROVED`，恒等式）：$T_{\rm c}=Z\big[Z\,P(u\nsim v)P(v\nsim w)-Z_5\big]$；即 MTP 等价于
$$Z_{u\nsim v}\,Z_{v\nsim w}\ \succeq\ Z_5\,Z$$
（逐单项）。这是"分离事件之积支配全分离"的正相关型陈述，与类分解互为两种坐标；两种坐标下"两端分离"的像集都可直接读出。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：$Q_3$ 的三个三元组乘全部 $12$ 条边，$[x_e^1]T_{\rm c}$ 逐单项非负（$36$ 例零负）；连同 R2111-A 的 $514$ 例，$A_e$ 门累计 $550$ 例零负。

(iv) 影响：R2110-A 起的全部归约（删缩递推到 $A_e$、叶/割边/终端无关块三族、判否 D-352/353/354）都在 $T_{\rm c}$ 口径内，不受本勘误影响；仅 D-350 与 R2106-A(iii) 须按本块重读。

(v) 状态：$T_{\rm c}\succeq0$ 仍 `CONJECTURAL`；靶与队列不变。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2115-A')
L7 = L7.replace('最新 R = R2115-A', '最新 R = R2116-A', 1)
clause = ('；勘误 D-355：四形即连接形，$T_{\rm c}=Z_{u\nsim v}Z_{v\nsim w}-Z_5Z$，D-350 撤回（R2116-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2116-A' not in L7:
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
