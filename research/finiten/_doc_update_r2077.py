import re, shutil

P = '随机图去环数.md'
shutil.copyfile(P, 'logs/backups/decycling_2026-10-31_pre_r2077.md')
t0 = open(P, encoding='utf-8').read()
L0 = t0.count('\n') + 1
B0 = len(t0.encode('utf-8'))
A6 = '## 6 严格下界机器'
assert t0.count(A6) == 1
BS = chr(92)

BLOCK_HEAD = (r"""**R2077-A（$\rho$-单射域的扩族：$\theta$ 族与 $K_{2,m}$ 上 $\rho$ 全定义且零碰撞 $\Rightarrow$ 又两个无穷族有 $T\succeq0$ 的显式单射证明；轮族不是 $\rho$-单射域）.**

(i) $\theta$ 族（`COMPUTATIONALLY_VERIFIED`）：$\theta(a,b,c)$（$s,t$ 间三条内点不交路，长度 $a,b,c$），取 $u=s$、$v=t$、$w$ 为第一支内部点。$\theta(2,2,2)$ 坏对 $189$、$\theta(2,3,4)$ $15\,645$、$\theta(3,3,3)$ $15\,435$、$\theta(2,2,4)$ $3645$：$\rho$ **全定义、碰撞 $0$**，紧桶 $95$、$2901$、$2804$、$939$ 全被双射。

(ii) $K_{2,m}$（`COMPUTATIONALLY_VERIFIED`）：取两分划侧的 $u,v$ 与非侧点 $w$。$m=3,4,5$：坏对 $189$、$2187$、$24\,057$，$\rho$ 全定义、碰撞 $0$，紧桶 $95$、$739$、$5423$ 全双射。

(iii) 轮族（`FALSE` 方向的读数）：$W_4,W_5,W_6$ 上 $\rho$ 定义率 $898/938$、$10\,597/11\,088$、$123\,798/129\,724$，碰撞 $1$、$8$、$41$。故轮族**不在** $\rho$-单射域内（D-342 的另一实例）；轮族需 twin-repair。

(iv) 结论：$T\succeq0$ 现对四个无穷族有"零碰撞注入"型证明：圈 $C_n$（$n\le9$ 已核、无圈性已证）、$\theta(a,b,c)$、$K_{2,m}$，加上 R2039-A 的森林族（$T\equiv0$）。这些族的共同结构是"每个坏对都有唯一臂像"；轮族与稠密图的反例说明该唯一性不是普遍的，其失效正是 twin-repair/Hall 的内容。

状态：(i)(ii) 门；(iii) 轮族读数；(iv) 结论；$T\succeq0$ 仍 `CONJECTURAL`，主靶 MTP 不变。(@@NL@@ 行，@@NB@@ B)

""")


def comp(txt):
    return txt.count('\n') + 1, len(txt.encode('utf-8'))


lines = t0.split('\n')
L7 = lines[6]
assert L7.startswith('最新 R = R2076-A')
L7 = L7.replace('最新 R = R2076-A', '最新 R = R2077-A', 1)
clause = (chr(65307) + '$\\theta$ 族与 $K_{2,m}$ 上 $\\rho$ 全定义零碰撞（又两个无穷族的显式单射证明），'
          r'轮族碰撞 $1/8/41$ 属 D-342（R2077-A）')
key = '三条 no-go（$15$ 态单 $' + BS + 'Delta$ 分解 R1939-A'
if 'R2077-A' not in L7:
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
