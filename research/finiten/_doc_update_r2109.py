import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2109.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2109-A（圈族 $T_{\rm c}$ 闭式：$n\le30$ 的 $4\,059$ 个弧长三元组全非负，若干情形给出显号乘积式）.**

(i) 闭式（`PROVED`）：$H=C_n$，三终端把圈分成弧长 $A,B,C$（$A+B+C=n$，$A,B,C\ge1$）。森林 $F\subsetneq E$ 的类由"哪条弧整段落入 $F$"决定：两条不能同时落入（否则 $F=E$），故
$$Z=(1+t)^n-t^n,\qquad n_1=\sum_{W\in\{A,B,C\}}t^{\,n-W}\big[(1+t)^W-t^W\big],$$
$$Z_{uv}=t^{A}\big[(1+t)^{B+C}-t^{B}(1+t)^{C}-t^{C}(1+t)^{B}+t^{B+C}\big],$$
$Z_{vw}$ 与 $Z_{uw}$ 由 $(A,B,C)$ 轮换得到。证明：全连通当且仅当 $F$ 含某条弧 $W$ 的补（该补是含三终端的极大子树），且恰有一条弧的补被含；$u\sim v$ 且 $w$ 分离时 $u\sim v$ 只能经弧 $A$，且 $B$、$C$ 两弧均不得整段落入 $F$，容斥即得。门：$n\le9$ 的全部 $83$ 个 $(A,B,C)$ 与子集 DP 逐系数相等。

(ii) 门（`COMPUTATIONALLY_VERIFIED`，由 (i) 的闭式）：$n\le30$ 的全部 $4\,059$ 个 $(A,B,C)$ 上 $T_{\rm c}=R^{uv}R^{vw}+ZR^{uw}-2ZD$ 逐系数非负，零负例。

(iii) 乘积式（`COMPUTATIONALLY_VERIFIED` 于所列情形）：$(2,2,1)$ 时 $T_{\rm c}=t(1+t)(1+2t)^4$；$(2,2,2)$ 时 $t^2(1+t)^2(1+2t)^4$；$(3,3,1)$ 时 $t(1+t)(1+3t+3t^2)^4$；$(3,3,3)$ 时 $t^3(1+t)^3(1+3t+3t^2)^4$；$(2,3,1)$ 时 $t(1+t)(1+2t)^2(1+3t+3t^2)^2$；$(4,3,1)$ 时 $t(1+t)(1+2t)^2(1+2t+2t^2)^2(1+3t+3t^2)^2$。所有因子系数非负，故这些情形是显号证明；一般 $(A,B,C)$ 的乘积式未定。

(iv) 与 Hall 侧一致：$v_3$ 移动族下 $Q_3$ 的 $(0,2,4)$ 亦逐桶零失败（$480\,480$ 坏对，$90\,451$ 桶），至此 $C_5$--$C_7$、$K_{3,3}$、$Q_3$ 的两个定义域三元组全部 Hall 闭合。

(v) 状态：圈族 $T_{\rm c}\succeq0$ 在 $n\le30$ 上 `COMPUTATIONALLY_VERIFIED`（闭式 `PROVED`）；全族 `OPEN`；一般图 `OPEN`。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2108-A')
L7 = L7.replace('最新 R = R2108-A', '最新 R = R2109-A', 1)
clause = ('；圈族 $T_{\\rm c}$ 得闭式，$n\\le30$ 的 $4\\,059$ 个弧长三元组系数全非负（R2109-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2109-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

blk = BLOCK.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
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
assert t.count(chr(9)) == 11, t.count(chr(9))
if not t.endswith('\n'):
    t += '\n'
io.open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block lines', blk.count('\n'), 'bytes', len(blk.encode('utf-8')))
