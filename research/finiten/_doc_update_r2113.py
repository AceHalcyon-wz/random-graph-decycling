import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2113.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2113-A（叶边乘积恒等式 $A_e=2T_{\rm c}(H/e)$：叶剥离闭合，$A_e\succeq0$ 的首个已证族）.**

(i) 引理（`PROVED`）：设 $e=(x,y)$，$y$ 为叶子且 $y\notin\{u,v,w\}$。则
$$A_e(H)=2\,T_{\rm c}(H/e),\qquad\text{从而}\qquad T_{\rm c}(H)=T_{\rm c}(H-e)+x_e(2+x_e)\,T_{\rm c}(H/e).$$
证明：$y$ 非终端，故"避开 $e$"与"含 $e$"两支的森林与 $H/e$ 的森林一一对应（前者 $y$ 孤立、后者 $y$ 被缩掉），且所有类权和相等：$Z^{\bullet}=Z^{\circ}$、$R^{\bullet}_{xy}=R^{\circ}_{xy}$（终端对不涉及 $y$）、$D^{\bullet}=D^{\circ}$。代入 $A_e$ 的六项得 $2(R_{uv}R_{vw}+ZR_{uw}-2ZD)=2T_{\rm c}(H/e)$。

(ii) 推论（`PROVED`）：若 $T_{\rm c}\succeq0$ 对 $H-e$ 与 $H/e$ 成立，则对 $H$ 成立（两项系数 $2$ 与 $1$ 均非负）。故对"可反复剥离非终端叶边直至无边图"的一切图，$T_{\rm c}\succeq0$ 逐单项成立；由 R2110-A(ii) 这同时给出 $A_e\succeq0$ 在该族上的全部实例。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：恒等式在多变量形式下 $100/100$ 例精确成立（随机 $n=5$--$7$、随机三终端、随机叶边；比较时删去 $e$ 对应坐标）。

(iv) 意义与残余：这是 $A_e\succeq0$ 的首个一般已证族。剥离只能在叶尖非终端时进行，故剩余靶收窄为"最小度 $\ge2$，且若有叶则叶尖为终端"的图；结合 R2024-A 的 3-连通归约，剩余实质是 $2$-连通核。

(v) 状态：$A_e\succeq0$ 在叶剥离族上 `PROVED`，一般情形 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2112-A')
L7 = L7.replace('最新 R = R2112-A', '最新 R = R2113-A', 1)
clause = ('；叶边恒等式 $A_e=2T_{\\rm c}(H/e)$ 使 $T_{\\rm c}\\succeq0$ 在叶剥离族闭合（门 $100/100$，R2113-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2113-A' not in L7:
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
