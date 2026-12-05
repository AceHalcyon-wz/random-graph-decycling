import re, shutil, io

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-11-01_pre_r2111.md')
t0 = io.open(P, encoding='utf-8', newline='').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK = r"""**R2111-A（$A_e$ 的两副本语义与门，$514$ 例零负；受限像集的 Hall 反例 D-352：搬移单射路线在 $A_e$ 上终止）.**

(i) 语义（`PROVED`）：$A_e$ 是 $T_{\rm c}$ 对 $x_e$ 的系数，故按两森林分解它是"恰有一个副本含 $e$"的（好对减坏对）计数。把"含 $e$ 的森林"等同于"$H/e$ 的森林"，$A_e$ 即
$$A_e=\sum_{(F,F')\in{\rm For}(H-e)\times{\rm For}(H/e)}\big[\mathrm{sign}(F,F'+e)+\mathrm{sign}(F'+e,F)\big],$$
其中 $\mathrm{sign}=1_{\rm good}-1_{\rm bad}$；故 $A_e$ 是两个不同图上的成对求和，也是消去一个副本后的对称化。

(ii) 门（`COMPUTATIONALLY_VERIFIED`）：$C_5$、$K_4$、$W_4$、$K_{3,3}$、三棱柱的全部（三元组，边）$514$ 例上，$[x_e^{1}]T_{\rm c}$ 逐单项非负，零负例。

(iii) 判否 D-352（`COMPUTATIONALLY_VERIFIED`）：把像集限制在"恰一个副本含 $e$"的子集（搬移 $F\to G$ 不改 $e$ 的归属，因 $e\notin F$），用 R2107-A/R2108-A 的臂与前缀移动族做逐桶 Hall，失败：$C_5$ 失败 $92/1175$ 桶、$120/2030$ 坏对无移动；$K_{3,3}$ 失败 $11\,148/192\,636$；三棱柱 $11\,976/178\,842$。故 $A_e\succeq0$ **不能**由本弧的搬移单射证明，注入路线在 $A_e$ 上终止。

(iv) 结论：$A_e\succeq0$ 需要非注入论证（代数恒等式，或按 $H-e$ 与 $H/e$ 的成对结构直接定号）。R2110-A 的归约因此被钉在最窄靶上，同时排除了最有力的证明工具。

(v) 状态：$A_e\succeq0$ `CONJECTURAL`；$T_{\rm c}\succeq0\Longleftarrow A_e\succeq0$ 已证；注入路线对 $A_e$ 判否。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2110-A')
L7 = L7.replace('最新 R = R2110-A', '最新 R = R2111-A', 1)
clause = ('；$A_e$ 门 $514$ 例零负、受限像集 Hall 判否 D-352（R2111-A）')
key = '三条 no-go（$15$ 态单 $' + chr(92) + 'Delta$ 分解 R1939-A'
if 'R2111-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

qlines = [k for k, l in enumerate(t.split('\n')) if l.startswith('（2026-11-01 八次改写')]
assert len(qlines) == 1, qlines
NEWQ = (r"（2026-11-01 九次改写：靶经 R2110-A 归约为单边交叉系数 $A_e\succeq0$；R2111-A 给出其两副本语义、"
        r"$514$ 例系数门，并判否其搬移单射（D-352）。队列：① $A_e\succeq0$ 的非注入论证——先做"
        r"$A_e$ 与 $T_{\rm c}$ 的成对恒等式试探（含 $e$ 加倍/细分两种改写），再试按 $H-e$ 与 $H/e$ 的分量型直接定号；"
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
