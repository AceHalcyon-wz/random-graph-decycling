# -*- coding: utf-8 -*-
"""Round: append R2164-A (T_c deletion-contraction induction architecture), update §0.0, §11.6."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2164.md')

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
R = r'''
R2164-A（$T_{\rm c}$ 的删—缩归纳架构：全图归约到单条跨图双线性不等式 DC；PROVED-恒等式加条件定理）：设 $H$ 为（多重）图、三终端，$e$ 为两端至多一个是终端的边。则五类计数向量满足逐坐标恒等式
$$z(H)=z(H-e)+t\,z(H/e),$$
证明：$H$ 的森林按是否含 $e$ 二分；含 $e$ 者收缩到 $H/e$，终端像仍互异（$e$ 至多一端为终端），连通类不变。于是
$$Q(z(H))=Q(z(H-e))+2t\,B\big(z(H-e),z(H/e)\big)+t^2Q(z(H/e)),$$
其中 $Q(c)=ab+ac+bc+c^2+cn-ne$、$B$ 为其极化式。基例：全部边都在终端对上时 $T_{\rm c}=r t(1+r t)\succeq0$（$r$ 为 $uw$ 的重数；门 $5/5$：$(p,q,r)=(2,3,4),(1,1,1),(0,2,3),(2,0,1),(0,0,1)$）。归纳结论（PROVED-条件）：若对一切 $(H,e)$（$e$ 至多一端为终端）有
$$(\mathrm{DC})\qquad B\big(z(H-e),z(H/e)\big)\succeq_{\rm coeff}0,$$
则 $T_{\rm c}\succeq0$ 对一切多重图成立——对边数归纳，每步只需 (DC) 与两个更小图的正性。故 $(BL)$/MTP 的全部内容被压到单条跨图双线性不等式，对象是一对删/缩孪生图（与 R1775-A/R1776-A 的 $(H_2)$ 同型）。
门：恒等式 $49/49$；归纳树 $25$ 个随机图（含重边）共 $4\,069$ 节点，(DC) 非负 $2\,022/2\,022$、$Q$ 非负 $4\,069/4\,069$、零违例；另 $B$ 在 $H$/$H+xy$（$169+99+44$ 例）、$H$/$H-e$（$60$）、$H$/$H/e$（$44$）、$H-e$/$H/e$（$51$）上全非负（随机 $n\le8$、含断图与重边）。脚本 `research/finiten/r2164_dccross.py`、`r2164b_induction.py`。
对抗审查：档次为路线突破候选——把 $T_{\rm c}$ 的证明义务从逐桶注入（R2136-C 的宽度无界障碍）换成一条不含宽度参数的两图双线性不等式，且与既有 $(H_2)$ 机器同型。硬伤：(DC) 不被 $T_{\rm c}$ 蕴含（严格强，反推不成立），且仅限 $e$ 至多一端为终端；$B$ 的负格 $(1,5)/(5,1)$ 仍是同型注入问题，只从“单图桶”升到“两图桶”。升档路径：把 R1778-A 的五型核 $K(\tau^+,\sigma)$ 搬作 (DC) 的逐型分解，或用 R1935-A 的相容对 $B_f\succeq0$ 结构。
与旧结论关系：R2163-A 的树耳传递是 (DC) 的特例（$H_1$ 与其加边）；本条给出比树耳更强的全图归纳骨架，且不依赖 $(q,Q,D)$ 或五格注入。（Δ行 $+8$，ΔB $+3\,310$）

'''
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

old = '最新 R = R2163-A。'
assert s.count(old) == 1
s = s.replace(old, '最新 R = R2164-A。', 1)

old2 = '；④ 证 $T_{\\rm c}$ 的 2-和传递单靶 CCP（$B(z(H),z(H/xy))\\succeq0$，R2163-A）。'
assert s.count(old2) == 1
new2 = ('；④ 证 $T_{\\rm c}$ 的删—缩单靶 DC（$B(z(H-e),z(H/e))\\succeq0$，R2164-A；'
        '全图归纳的唯一前提，$(H_2)$ 同型）。')
s = s.replace(old2, new2, 1)

# adversarial review paragraph in §11.6 (append at end of section)
ANCH = '净判断：两条弧都只收窄窗口、未拿下任何一侧；$(U)$ 与 $(L)$ 仍各自 `OPEN`。'
assert s.count(ANCH) == 1
s = s.replace(ANCH, ANCH + '\n\nR2164 弧审稿（增量）：删—缩架构把 $T_{\\rm c}$ 的全图义务压到单条 (DC) $B(z(H-e),z(H/e))\\succeq0$，是 R2140 收束以来第一次摆脱逐桶宽度参数；若 (DC) 证成，则 $T_{\\rm c}\\succeq0$ 全图无条件，$(BL)$ 链闭合。硬伤：(DC) 不被 $T_{\\rm c}$ 蕴含（严格强）；定义域限 $e$ 至多一端为终端；负格 $(1,5)/(5,1)$ 仍为同型注入，只从单图桶升到两图桶。升档路径：R1778-A 五型核作逐型分解，或 R1935-A 相容对结构。', 1)

assert '\r' not in s and '\t' not in s
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n1 = len(s.encode('utf-8')); l1 = s.count('\n')
print('bytes %+d lines %+d pipes %d dollars_even %s' % (n1 - n0, l1 - l0, s.count('|'), s.count('$') % 2 == 0))
