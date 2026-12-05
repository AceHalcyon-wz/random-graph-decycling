# -*- coding: utf-8 -*-
"""Append R2168-A, rewrite §0.0, add §11.6 arc-audit line; report deltas."""
import io, shutil

P = 'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
BASE = 551701
s = io.open(P, encoding='utf-8', newline='').read()
n0 = len(s.encode('utf-8')); l0 = s.count('\n')
shutil.copy2(P, 'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-02_pre_R2168.md')

R = r'''
R2168-A（因子 $2$ 控制的系数级强化与逐壳松紧剖面；COMPUTATIONALLY_VERIFIED 加推导）：两项。

(i) 系数级因子 $2$（COMPUTATIONALLY_VERIFIED，$6\,876$ 例）：文献界 $Z_G\partial_{ef}Z\le(2-\tfrac2m)\partial_eZ\partial_fZ$ 在均匀权重下于本项目的电池上逐 $t$ 系数成立，即多项式不等式
$$(2-\tfrac2m)\,Z_{u\nsim v}(G-e)\,Z_{v\nsim w}(G-f)\ \succeq_{\rm coeff}\ Z_G\,Z_1(H),$$
且 $R2167-A$ 导出的单侧界也随之为系数级：$T_{\rm c}(H)\succeq_{\rm coeff}-\big[(2-\tfrac2m)(1+t)^2-1\big]Z_{u\nsim v}(H)Z_{v\nsim w}(H)$（同一电池 $6\,876$ 例零违例；系数级蕴含值级，故 R2167-A 的值级结论自动保留）。此步把 $(BL)$ 的缺口变成"逐壳的相对亏空 $\le(2-\tfrac2m)(1+t)^2$"。

(ii) 逐壳松紧剖面（COMPUTATIONALLY_VERIFIED）：定义 Kahn 比 $\rho_m=[t^m](Z_HZ_1)/[t^m](Z_{u\nsim v}Z_{v\nsim w})$。$6\,876$ 例上全局最大为 $1.000000$，且只在平凡壳 $m=0$；非平凡壳的均值随 $m$ 递减：$m=1$ 为 $0.9294$、$m=2$ 为 $0.8329$、$m=3$ 为 $0.6849$、$m=4$ 为 $0.4926$、$m=5$ 为 $0.7035$、$m=6$ 为 $0.5648$、$m=7$ 为 $0.5541$、$m=8$ 为 $0.3717$（各壳样本 $1\,560$–$6\,876$）。故要点：非平凡壳均有余量（最小均值余量 $7\%$ 在 $m=1$），且没有把紧性集中在中间壳；这与"$(BL)$ 的紧桶全在 $\rm coef=0$"的桶级读法不矛盾（后者是桶内、前者是整壳）。

门：长电池 $6\,876$ 个（图, 相邻边对, 三元组）逐 $t$ 系数检验，两个多项式 $D=(2-\tfrac2m)AB-Z_GC$ 与 $D_2=(2-\tfrac2m)(1+t)^2n_1n_2-Z_HZ_1$ 均零负系数；剖面 JSON `research/finiten/r2168_profile.json`，脚本 `r2168_coeffwise.py`、`r2168_profile.py`。与旧结论关系：R2167-A 的值级因子 $2$ 界升为系数级（电池上）；$(BL)$ 状态不变（`BLOCKED-BY-OPEN-CONJECTURE(Kahn)`），但缺口现在有逐壳的显式相对刻度。（@@DELTA@@）

'''

ANCHOR6 = '\n## 6 严格下界机器\n'
assert s.count(ANCHOR6) == 1
s = s.replace(ANCHOR6, R + ANCHOR6, 1)

NEW00 = '\n'.join([
 '最新 R = R2168-A。主靶：$T_{\\rm c}\\succeq0$ 的唯一剩余义务 CP为主线；$(BL)$ 保持 `BLOCKED-BY-OPEN-CONJECTURE(Kahn)`，残余定义域为"含 $K_4$ minor 且 $t$ 中间值"。',
 '净结论：因子 $2$ 控制升为系数级（$6\\,876$ 例，R2168-A），故 $T_{\\rm c}$ 有逐壳相对亏空界；逐壳 Kahn 比除平凡 $0$ 壳外均值 $0.37$–$0.93$（$m=1$ 仅 $7\\%$ 余量），紧性不在中间壳。',
 '已证族（可直接引用）：割点零点与同块因子化（R2128-A/R2150-A/R2166-A）、$2$-和类律（R2131-A）、叶剥离（R2113-A）、终端无关块（R2115-A）、单圈合成（R2125-A）、$\\theta$ 显号分解（R2126-A/R2127-A）、圈族闭式（R2109-A）、VC-3 全线（R1939-A–R1949-A）、SP 全族（Erickson，R2167-A）。',
 '机检边界：CP $42\\,124$ 例、DC $22\\,886$ 例、因子 $2$ 界值级 $140\\,808$ 例与系数级 $6\\,876$ 例、割点因子化 $120/120$ 零违例；$T_{\\rm c}$ 系数门 $10\\,504+16\\,610$；真类标号多元门 $64+128$；$Q_3$ 全部 $56$ 三元组 $5\\,577\\,260$ 单项；$\\Delta\\succeq0$ 穷举 $n\\le6$（$514\\,278$ 例）与 $n=7$ $2$-连通 $m\\le9$（$3\\,447\\,780$ 例）。',
 '下一动作：① $(U)$ 的 F24 GAP-4 小 $n$ 判定；② 含 $K_4$ minor 的 $2$-连通核上 Wagner SOS 形态的非注入定号；③ $(L)$ 的 value-level 单点加硬核族（R1551-B 合规重定标）；④ $(L)$ 计数塌缩（GAP-42 的 profile 律）。文档统计见 §12 末。',
])
i0 = s.find('最新 R = ')
assert s.count('最新 R = ') == 1
j0 = s.find('下一动作：', i0)
assert s.count('下一动作：') == 1
assert 0 < j0 - i0 < 6000
j1 = s.find('\n', j0)
s = s[:i0] + NEW00 + s[j1:]

A = ('R2166–R2168 弧审稿（增量）：把 $T_{\\rm c}\\succeq0$ 精确识别为 Kahn/Grimmett–Winkler 负相关猜想（一般图全 $t$ 仍 OPEN），'
     '并以完全对数凹的因子 $2$ 界给出 $T_{\\rm c}$ 首个通用单侧界（系数级；$t=1$ 常数 $7-8/m$）；配合割点同块因子化、'
     '顶壳 $\\tau^2u_e(f)^2$（$80/80$）与 SP 全族闭包，残余定义域压到"含 $K_4$ minor 且 $t$ 中间值"。'
     '净判断：把局部技术目标重述为公开猜想是负向但必要的定位，本身不构成 P1a 推进。硬伤：(a) $(BL)$ 的系数级义务严格强于 Kahn 值级，'
     '不能用值级或大 $\\lambda$ 定理替代；(b) 逐壳 Kahn 比 $0.37$–$0.93$（$m=1$ 仅 $7\\%$ 余量），有余量但不足以给证法；'
     '(c) $2$-连通核上除顶壳外的中间壳仍无证书。升档路径：只在"含 $K_4$ minor 且 $t$ 中间值"上寻找非注入的代数定号（Wagner SOS 形态），'
     '或放弃 $(BL)$ 改走 $(L)$ 的计数塌缩。')
AN12 = '\n## 12 当前状态、依赖地图与下一步\n'
assert s.count(AN12) == 1
s = s.replace(AN12, '\n' + A + '\n' + AN12, 1)

assert '\r' not in s and '\t' not in s
s = s.replace('@@DELTA@@', 'TMPDELTA')
for _ in range(3):
    n1 = len(s.encode('utf-8'))
    dl0 = s.count('\n') - l0
    if 'TMPDELTA' in s:
        s = s.replace('TMPDELTA', 'Δ行 $+%d$，ΔB $+%d$' % (dl0, n1 - BASE))
    else:
        import re
        s = re.sub(r'Δ行 \$[+]\d+\$，ΔB \$[+]\\,?\d+\$', 'Δ行 $+%d$，ΔB $+%d$' % (dl0, n1 - BASE), s, count=1)
io.open(P, 'w', encoding='utf-8', newline='\n').write(s)
n2 = len(s.encode('utf-8'))
print('bytes %+d (final %d) lines %+d pipes %d dollars_even %s' % (
    n2 - BASE, n2, s.count('\n') - l0, s.count('|'), s.count('$') % 2 == 0))
