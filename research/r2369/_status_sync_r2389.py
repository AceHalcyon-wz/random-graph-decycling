# -*- coding: utf-8 -*-
import io
import shutil

DOC = r'd:/Users/15272/Desktop/AI4MATH/随机图去环数.md'
A_STATUS = '最新 R = R2386-A。P1a 未达成'
A_001 = '### 0.1 对象与目标'
A_QHEAD = '当前队首（R2386-A 后）'

STATUS = r'''最新 R = R2389-A。P1a 未达成；$(U)$、$(L)$ 均未证；$\mathcal K$ 仍 `CONDITIONAL`。

R2387–R2389：悬垂非终端边给出值级恒等式 $\Phi(G;w_e)=(1+w_e)^2\Phi(G-e)$（R2388-A），故 $\mathcal K$ 可约化到"非终端顶点度 $\ge2$"的核；该因子化不适用于非悬垂边（R2389-A 显式反例 $-t^6-5t^5-6t^4-2t^3$）。

路线状态：内部边八情形闭合（R2384-A）、单收缩闭式（R2385-A）、非终端边求和非负仍为唯一义务；$\mathcal T$ 载体、$p_ap_b\ge p_n$、无条件+FKG、per-edge 归纳、Gram 骨架、悬垂边推广均已判死。

下一步（§10.5 队首）：① 核图非终端边的对偶交叉和 $\ge0$；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。

文档统计：唯一权威 `随机图去环数.md`；行数与字节数以文件系统实时统计为准，不在正文自指。维护纪律见 §12.10。

'''

QHEAD = r'''当前队首（R2389-A 后）：① 核图（非终端顶点度 $\ge2$）上非终端边的对偶交叉和 $\sum_e[Z_A(G/e)Z_B(G)+Z_A(G)Z_B(G/e)-Z_1(G/e)Z(G)-Z_1(G)Z(G/e)]\ge0$；② 稳定 BP 不动点存在性下重建 P 扇率级参照；③ 3-连通 R 结点 $\mathrm{LS}_R$ 显号证书。悬垂边推广已由 R2389-A 否证，不得再用。'''

raw = io.open(DOC, encoding='utf-8', newline='').read()
shutil.copy2(DOC, r'd:/Users/15272/Desktop/AI4MATH/logs/backups/decycling_2026-11-08_r2389b.md')
j = raw.index(A_STATUS)
k = raw.index(A_001, j)
s = raw[:j] + STATUS + raw[k:]
j = s.index(A_QHEAD)
k = s.index('\n', j)
s = s[:j] + QHEAD + s[k:]
assert s.count(A_001) == 1
assert s.count('|') == raw.count('|')
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
print('ok', s.count('\n'), len(s.encode('utf-8')))
