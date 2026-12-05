import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2087.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2087-A（臂引理第一部分的直接核验：$\mathrm{cl}(G-A_u)=vw$ 与 $\mathrm{cl}(G-A_w)=uv$ 在 $8617$ 坏对上零违例）.**

(i) 核验（`COMPUTATIONALLY_VERIFIED`）：对 $C_7$（$855$ 坏对）、$K_4$（$76$）、$W_4$（$1062$）、$K_{3,3}$（$6624$）逐坏对计算真 Steiner 中心 $m$ 与两臂 $A_u,A_w$，再算 $\mathrm{cl}(G-A_u)$ 与 $\mathrm{cl}(G-A_w)$：
- $\mathrm{cl}(G-A_u)=vw$：$A_u$ 非空的 $720/52/846/5088$ 例全部命中，违例 $0$；
- $\mathrm{cl}(G-A_w)=uv$：$810/52/846/3552$ 例全部命中，违例 $0$。
合计 $8617$ 个坏对、零违例。

(ii) 读法：R2069-A(iv) 分两句——第一句（$G-A_u\in\mathrm{cl}(vw)$、$G-A_w\in\mathrm{cl}(uv)$）是唯一路恒等式，本条给出直接机检；第二句（$F\cup A$ 无圈且 $m$ 的 $F$-分量指定 $\Rightarrow$ 类对合法）才是带条件的部分，其失效形态已由 R2080-A 分为三类成因。故"臂失效"永远来自第二句，不来自第一句。

(iii) 口径：三点互异、简单图、权重 $1$；$A_u$ 或 $A_w$ 为空（$m$ 与端点重合）时该侧不计入分母。

状态：(i) 核验；(ii)(iii) 读法与口径；覆盖定理仍 `OPEN`（第二句的三类成因），$T\succeq0$ 仍 `CONJECTURAL`。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2086-A')
L7 = L7.replace('最新 R = R2086-A', '最新 R = R2087-A', 1)
clause = (chr(65307) + '臂引理第一部分直接核验：$\\mathrm{cl}(G-A_u)=vw$、$\\mathrm{cl}(G-A_w)=uv$ '
          r'在 $8617$ 坏对上零违例（失效只来自第二部分；R2087-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2087-A' not in L7:
    assert L7.count(key) == 1, L7.count(key)
    L7 = L7.replace(key, clause[1:] + chr(65307) + key, 1)
L7 = re.sub(r'文档统计：\d+ 行 / \d+ B。', '文档统计：@@TL@@ 行 / @@TB@@ B。', L7, count=1)
assert '@@TL@@' in L7
lines[6] = L7
t = '\n'.join(lines)

blk = BLOCK_HEAD.replace('@@NL@@', '0').replace('@@NB@@', '0')
for _ in range(20):
    nl = blk.count('\n')
    nb = len(blk.encode('utf-8'))
    newblk = BLOCK_HEAD.replace('@@NL@@', str(nl)).replace('@@NB@@', str(nb))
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
assert t.count(chr(9)) == 11
open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
