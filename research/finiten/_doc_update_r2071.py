import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2071.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1

BLOCK_HEAD = r"""**R2071-A（勘误 D-341：臂族中心点实现错误；修正后"锁死对"消失——$55\,117$ 坏对零例外、$19\,779$ 桶 Hall 全过）.**

(i) 勘误（`D-341`）：R2069-A(v) 与 R2070-A(ii)(iii) 所用的中心点函数取"从 $v$ 沿 $u$--$v$ 路回溯的首个落在 $w$-可达集的顶点"，而 $w$ 的可达集含最短路上的每个顶点，故它恒返回 $v$。于是两次门实际测的是"**$v$ 基点臂**"（路径 $v\to u$、$v\to w$ 的边集）这一合法但与文字不符的重分配族。R2069-A(iv) 的引理陈述不受影响（其证明用真中心：$G$ 为森林时唯一 $u$--$v$ 路 $=A_u\cup A_v$，故 $G-A_u$ 的类恒为 $vw$）；受影响的是门读数与"锁死对"结论。

(ii) 修正臂族（`PROVED` $+$ 门）：真中心 $m$ 是三对路 $P_{uv},P_{vw},P_{uw}$ 的唯一公共顶点；取 $A_u,A_w$ 为 $m$ 到 $u,w$ 的臂，R2069-A(iv) 的两条结论逐字成立。修正后臂单独覆盖坏对 $76\%$--$100\%$：$W_4$ $905/1062$、$K_{3,3}$ $6276/6624$、随机例（$n=7,m=9$）$6642/8424$；$C_3,C_4,C_5$、五棱锥、蝴蝶为 $100\%$。

(iii) 锁死对消失（`COMPUTATIONALLY_VERIFIED`）：取移动族 $=$ 真中心臂 $+$ $v$ 基点臂 $+$ 单边转移 $+$ 基交换，在 $8$ 个具名图（$8037$ 坏对、$3127$ 桶）与 $17$ 个随机例（$47\,080$ 坏对、$16\,652$ 桶）上**无锁死对**（$0/55\,117$）且**桶级 Hall 全部成功**（$0/19\,779$）。R2070-A(ii)(iii) 的"锁死 $4$""Hall 失败 $3$"作废——二者都是 D-341 的读数，不是 $T$ 的结构现象。

(iv) 下一步：$T\succeq0$ 的剩余内容只剩**单射性**（Hall 条件本身），"无合法移动"这一类已在全部 $55\,117$ 个坏对上消失。攻关顺序：(甲) 覆盖定理——真中心臂与单边转移的并已覆盖（纯唯一路论证，$m\neq v$ 与 $m=v$ 两情形），(乙) 再对 Hall 用 twin-repair 局部化（R2070-A(iii) 已把碰撞刻画为孪生交换）。

状态：(i) 勘误；(ii) 修正臂族；(iii) 新门；(iv) 下一步；$T\succeq0$ 仍 `CONJECTURAL`（残余只剩 Hall），MTP 与主靶不变。(@@NL@@ 行，@@NB@@ B)

"""


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2070-A')
L7 = L7.replace('最新 R = R2070-A', '最新 R = R2071-A', 1)
old = (r'；臂优先注入规则碰撞 $5/8037$ 且全为 twin-exchange、随机 $47\,076$ 坏对中锁死 $4$ 与 '
       r'Hall 失败 $3/16\,652$ 桶（R2070-A）')
new = (r'；臂优先注入规则（R2070-A）；R2071-A 勘误 D-341（中心点函数恒返回 $v$）：修正臂族下'
       r'锁死 $0/55\,117$、桶级 Hall 失败 $0/19\,779$，残余只剩单射性')
if old in L7:
    L7 = L7.replace(old, new, 1)
else:
    key = '三条 no-go（$15$ 态单 $\\Delta$ 分解 R1939-A'
    assert L7.count(key) == 1
    L7 = L7.replace(key, new[1:] + '；' + key, 1)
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
