import re, shutil, io
P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2131.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1; B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2131-A（$2$-和类律：五类权和在 $2$-和下是 $(Z_2,X_2)$ 的线性型；终端同侧）.**

(i) 定理（`PROVED`）：设 $H=H_1\cup_{xy}H_2$ 为沿 $\{x,y\}$ 的 $2$-和（两侧只共享这两点、无公共边），三终端全在 $H_1$。记 $X_2=R_{xy}(H_2)$，并对每个类 $P\in\{1,uv,uw,vw,5\}$ 记 $Z_P(H_1)$ 与 $Z_P(H_1+xy)$（$H_1$ 加虚拟边 $xy$）。则
$$Z_P(H)=(Z_2-X_2)\,Z_P(H_1)+X_2\,\big(Z_P(H_1+xy)-Z_P(H_1)\big)/t .$$
证明：森林 $F=F_1\uplus F_2$ 分解；$F_2$ 不含 $x\sim y$ 时任取 $F_1$（类不变，贡献 $(Z_2-X_2)Z_P(H_1)$）；$F_2$ 含 $x\sim y$ 时须 $F_1$ 中 $x\nsim y$，此时类由"$F_1$ 加虚拟边 $xy$"决定，而含 $xy$ 的闭包森林数（按 $F_1$ 的边数计权）为 $(Z_P(H_1+xy)-Z_P(H_1))/t$。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$H_1=$ 路 $0$--$2$--$1$、$H_2=$ 路 $0$--$3$--$1$（并为 $C_4$）的全部四个域内配置，六个类的逐系数恒等全部成立（$24/24$）。

(iii) 推论（`PROVED`）：五类权和在 $2$-和下是 $(Z_2,X_2)$ 的**线性型**；故 $T_{\rm c}(H)$ 是 $(Z_2,X_2)$ 的二元二次型，系数取自 $H_1$ 与 $H_1+xy$ 的类权和。

(iv) 剩余问题：该二次型的系数矩阵是否逐单项半正定？若 $H_1$ 侧两项（$T_{\rm c}(H_1)$ 与"$\beta$ 系统"的 $T_{\rm c}$）与交叉项均非负，则 $2$-和方向闭合；这与 D-358 的平方值 $[t(1+t)]^2$ 相容。

(v) 状态：类律 `PROVED`；二次型的定号 `OPEN`。(@@NL@@ 行，@@NB@@ B)

"""
def comp(txt): return txt.count('\n') + 1, len(txt.encode('utf-8'))
lines = t0.split('\n'); L7 = lines[6]
assert L7.startswith('最新 R = R2130-A')
L7 = L7.replace('最新 R = R2130-A', '最新 R = R2131-A', 1)
clause = ('；$2$-和类律（五类权和为 $(Z_2,X_2)$ 的线性型）已证，$2$-和方向的定号转为其二次型问题（R2131-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2131-A' not in L7:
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
