import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2110.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2110-A（删缩递推：$T_{\rm c}\succeq0$ 归约到单边交叉系数 $A_e\succeq0$；两道门零违例）.**

(i) 递推（`PROVED`）：对任意图 $H$、边 $e$ 与三终端（允许重合；$R^{xy}$ 按终端集合语义、$D=R^{\{u,v,w\}}$），记上标 ${\bullet}$ 为"避开 $e$"、${\circ}$ 为"含 $e$"（即 $H/e$）分量，则
$$T_{\rm c}(H)=T_{\rm c}(H-e)+x_e\,A_e(H)+x_e^{2}\,T_{\rm c}(H/e),$$
$$A_e=R^{\bullet}_{uv}R^{\circ}_{vw}+R^{\circ}_{uv}R^{\bullet}_{vw}+Z^{\bullet}R^{\circ}_{uw}+Z^{\circ}R^{\bullet}_{uw}-2Z^{\bullet}D^{\circ}-2Z^{\circ}D^{\bullet}.$$
证明：$R^{xy},Z,D$ 对每条边权多重仿射，$T_{\rm c}$ 对 $x_e$ 至多二次，按 $x_e^{0},x_e^{1},x_e^{2}$ 展开即得；含 $e$ 的森林与 $H/e$ 的森林一一对应且 $x,y$ 连通性保持（终端重合时"恒连通"亦保持）。

(ii) 归纳推论（`PROVED`）：若对一切 $(H,e)$ 有 $A_e\succeq0$（逐单项非负），则对一切 $H$ 有 $T_{\rm c}\succeq0$。证明：对边数归纳；单项 $\alpha$ 满足 $\alpha_e\in\{0,2\}$ 时落到 $H-e$ 或 $H/e$（更小图），$\alpha_e=1$ 时由 $A_e\succeq0$；无边图 $T_{\rm c}\in\{0,1\}$。

(iii) 门（`COMPUTATIONALLY_VERIFIED`）：(a) 单变量交叉项（令其余权全为 $t$）在随机 $n=4$--$6$ 图、全部边 $e$、随机三终端上 $3\,519$ 例零负，且 $T_{\rm c}(H)-T_{\rm c}(H-e)-t^{2}T_{\rm c}(H/e)$ 恒被 $t$ 整除；(b) 多元交叉系数 $[x_e^{1}]T_{\rm c}$ 在 $1\,102$ 例上逐单项零负。

(iv) 结论：主靶从"两森林的桶级不等式"$T_{\rm c}\succeq0$ 归约到**单边交叉系数** $A_e\succeq0$。$A_e$ 只涉及"避开同一条边 $e$"与"含 $e$"两支，不再有两个独立副本，是本弧找到的最窄纸面口。

(v) 状态：$A_e\succeq0$ `CONJECTURAL`；递推与归纳推论 `PROVED`；其余链条维持。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2109-A')
L7 = L7.replace('最新 R = R2109-A', '最新 R = R2110-A', 1)
clause = ('；$T_{\\rm c}\\succeq0$ 经删缩递推归约到单边交叉系数 $A_e\\succeq0$（两门 $3\\,519$ 与 $1\\,102$ 例零违例，R2110-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2110-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 七次改写')]
assert len(qlines) == 1, qlines
NEWQ = (r"（2026-11-01 八次改写：靶 $T_{\rm c}\succeq0$ 经删缩递推归约为单边交叉系数 $A_e\succeq0$（R2110-A）。"
        r"队列：① $A_e\succeq0$ 的纸面证明——先试 $A_e$ 等于某个较小图 $T_{\rm c}$ 的恒等式，否则沿用臂搬移单射；"
        r"② Petersen 与 $K_{4,4}$ 的定义域门；③ 若两轮内不闭合，按 §12.6 丙路径收束。）")
tl = t.split('\n')
tl[qlines[0]] = NEWQ
t = '\n'.join(tl)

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
