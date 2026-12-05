# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1894-A（$n\le6$ **全部**图的闭合：$514\,278$ 例零违例；`EXHAUSTIVE CLOSURE`）**：补齐稠密尾与两处小缺口，使 $n\le6$ **所有连通图 $\times$ 所有终端三元组**全部穷举完毕：
$$n=6,\ m=10..15:\ 4938\ \text{图},\ 98\,760\ \text{例};\quad n=5,\ m=9,10:\ 11\ \text{图},\ 110\ \text{例};\quad n=4,\ m=6:\ 1\ \text{图},\ 4\ \text{例};$$
全部 $0$ 违例（其中 $m=10..15$ 一档耗机器约 $8$ 分钟，$m=10{:}2997$ 图、$m=11{:}1365$、$m=12{:}455$、$m=13{:}105$、$m=14{:}15$、$m=15{:}1=K_6$）。
**闭合定理（穷举，非证明）**：
$$\boxed{\ \Delta\succeq_{\rm coeff}0\ \text{对一切}\ n\le6\ \text{的图与一切终端三元组成立（穷举 }\mathbf{514\,278}\ \text{例零违例）}\ }$$
（不连通图由 R1839-A 的块因子化归到含终端的连通块，故只须连通图。）
**分档账本**（便于复核）：R1891-A $m=n+1$ 档 $116\,074$；R1892-A $n=6,m=8$ 档 $123\,300$；R1893-A $m=n$ 档 $75\,480$ $+$ $n=5$ 的 $m=7,8$ 档 $1\,650$ $+$ $n=6,m=9$ 档 $98\,900$；本轮 $98\,760+110+4$；合计 **$514\,278$**。森林（圈秩 $0$）不计入，由 R1846-A **无条件证明**。
**意义与边界**：这是 $\Delta\succeq0$（$\Leftrightarrow$ 系数级 Kahn $k=2$）在**有限范围**内的最终穷举结论——反例只能出现在 $n\ge7$。配合 R1846-A（森林）、R1874-A/R1876-A（路族两切片）、R1857-A（顶壳恒等式）与 R1879-A（割点乘性），$(L)$ 侧的**可机检部分**已到边界；**证明侧**仍只差一个统一恒等式（D-310 已排除「分类」路线）。
**门脚本**：逐 $m$ 穷举（后台任务，输出已归档：$n=6$ 的 $m=10..15$ 全档 $0$ 违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1894.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1894 本轮差分**：%d 行 / %d B（相对 R1893 后基线 3460 行 / 739875 B）；增量 $=$ §9.8 的 R1894-A（$n\le6$ **全部**图闭合：$514\,278$ 例零违例 $+$ 分档账本）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1894-A)** **$n\le6$ 全部图的穷举闭合**：$\Delta\succeq_{\rm coeff}0$ 对一切 $n\le6$ 的图与一切终端三元组成立，**$514\,278$ 例零违例**（R1891-A $116\,074$ $+$ R1892-A $123\,300$ $+$ R1893-A $75\,480+1\,650+98\,900$ $+$ 本轮 $98\,760+110+4$；$n=6,m=10..15$ 稠密尾 $4938$ 图 / $98\,760$ 例全过）。反例只能在 $n\ge7$；证明侧仍只差统一恒等式。""")
if 'R1894-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1894（$n\le6$ 闭合）**：全部图穷举，$514\,278$ 例零违例。"""
if 'R1894（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1894-A**：**$n\le6$ 全部图的穷举闭合** —— $\Delta\succeq_{\rm coeff}0$ 对一切 $n\le6$ 的图与一切终端三元组成立，**$514\,278$ 例零违例**（$n=6,m=10..15$ 稠密尾 $4938$ 图/$98\,760$ 例；$n=5,m=9,10$ $110$；$n=4,m=6$ $4$）。反例只能在 $n\ge7$；证明侧只差统一恒等式。\n')
if 'R1894-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
