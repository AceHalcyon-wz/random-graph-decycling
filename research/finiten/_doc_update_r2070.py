import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2070.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK_HEAD = r"""**R2070-A（注入形的局部规则判否 D-340；臂优先规则近单射且碰撞全为 twin-exchange；随机 $47\,076$ 坏对的缺陷计数）.**

(i) 判否 D-340（`FALSE`）：两类自然局部规则都不是单射——"取字典序最小像"在 $K_{3,3}$ 上碰撞 $1886$、$W_4$ 上 $195$、五棱锥 $54$、蝴蝶 $6$；"按固定优先级取首个合法移动"碰撞 $872$（$K_{3,3}$）、$99$（$W_4$）。故 $T\succeq0$ 的单射不能由逐对局部规则给出，必须用全局配置（Hall/匹配），这与 (iii) 的等价一致。

(ii) 臂优先规则的门（`COMPUTATIONALLY_VERIFIED`）：规则为"先试 Steiner 臂重分配 $(F\cup A_u,G-A_u)$、$(F\cup A_w,G-A_w)$，再试单边转移（最小下标），再试基交换"。$8$ 个具名图（$C_3,C_4,C_5,K_4,W_4,K_{3,3}$、蝴蝶、五棱锥）坏对 $8037$、碰撞仅 $5$（$W_4$ 一例、$K_{3,3}$ 四例）；随机 $17$ 例（$n=6$--$7$、$m=7$--$9$）坏对 $47\,076$、碰撞 $207$（$0.44\%$）、无移动的锁死对 $4$（$0.0085\%$）、桶级 Hall 失败 $3/16\,652$（$0.018\%$）。

(iii) 碰撞的结构刻画（`COMPUTATIONALLY_VERIFIED`，$5/5$ 显式核对）：每例碰撞都是 twin-exchange——两个坏对 $(F,G)$、$(F',G')$ 满足 $F'=F-e'+e$、$G'=G-e+e'$（$e\in G\setminus F$、$e'\in F\setminus G$），且二者的臂优先像相同。故碰撞不是结构失效，而是"两孪生坏对争同一像"的歧义；$W_4$ 的最小例：$F=\{(2,3),(3,4)\}$、$G=\{(0,3),(0,4),(1,4),(2,4)\}$ 与 $F=\{(0,4),(3,4)\}$、$G=\{(2,3),(0,3),(1,4),(2,4)\}$ 均映射到 $(F'',G'')=(\{(0,4),(2,3),(3,4)\},\{(0,3),(1,4),(2,4)\})$。

(iv) 结论：$T\succeq0$ 的剩余内容精确化为两条局部陈述——(甲) 锁死对的排除（只需 $4$ 个样本的结构定理），(乙) twin-repair（孪生对中至少一方可改投另一像）。二者都是有限局部命题，且都不涉及 $t$ 的大小、$n$ 的上界或图类；MTP 链的其余部分（R2069-A(i) 规范形、(iv) 臂引理、R2034-A--R2065-A 的归约）不受本条影响。

状态：(i) 判否；(ii)(iii) 门与刻画；(iv) 结论；$T\succeq0$ 仍 `CONJECTURAL`（残余已是两条局部命题），MTP 与主靶不变。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2069-A')
L7 = L7.replace('最新 R = R2069-A', '最新 R = R2070-A', 1)
add = (r'；臂优先注入规则碰撞 $5/8037$ 且全为 twin-exchange、随机 $47\,076$ 坏对中锁死 $4$ 与 '
       r'Hall 失败 $3/16\,652$ 桶（R2070-A）')
key = '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A'
if add not in L7:
    assert L7.count(key) == 1
    L7 = L7.replace(key, add[1:] + '；' + key, 1)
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
open(P, 'w', encoding='utf-8', newline='\n').write(t)
L1, B1 = comp(t)
print('OK', L0, '->', L1, 'lines;', B0, '->', B1, 'B; delta', L1 - L0, B1 - B0)
print('R block:', blk.count('\n'), 'lines', len(blk.encode('utf-8')), 'B')
