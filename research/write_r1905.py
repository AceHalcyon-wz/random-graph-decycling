# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1905-A（门账本总表；`LEDGER`）**：把本段所有可复核门的**规模与结果**汇成一表（每条均可用对应脚本重跑；格式为「条目：例数／违例」）：
**（一）$\Delta\succeq_{\rm coeff}0$ 的穷举**：R1891-A（圈秩 $2$，$n\le6$）：$116\,074/0$；R1892-A（$n=6,m=8$）：$123\,300/0$；R1893-A（$m=n$ 档）：$75\,480/0$、$n=5$ 的 $m=7,8$：$1\,650/0$、$n=6,m=9$：$98\,900/0$；R1894-A（$n=6,m=10..15$ 稠密尾 $4938$ 图）：$98\,760/0$、$n=5,m=9,10$：$110/0$、$n=4,m=6$：$4/0$。**合计 $514\,278$ 例，违例 $0$**（即 $n\le6$ 全部图与全部终端三元组）。
**（二）$\Delta\succeq_{\rm coeff}0$ 的具名稠密端**：R1904-A（$K_5,K_6,K_{3,3},$ 八面体、Petersen 的全部终端三元组）：$190/0$（其中 Petersen 的 $120$ 个三元组是唯一新增覆盖）。
**（三）$(BL)$（$\Phi\succeq_{\rm coeff}0$）**：R1861-A $229/0$；R1862-A $310/0$；R1866-A $331/0$；R1899-A（$n=8,9$）$149/0$；R1902-A（$2$-连通归约类，$n=6..8$）$70/0$。**合计 $1\,089$ 例，违例 $0$**。
**（四）代数与恒等式门（逐项相等即通过）**：R1874-A（路族闭式，$m_1+m_2\le30$ 全代数）：$240/240$；R1876-A（$(0,1,2)$ 族 $i\ge3$ 零定理的因子化）：$83/83$；R1889-A（三条承重公式独立重算）：$21/21$；R1895-A（$\mathrm{Cov}(e,f)=-t^2\Delta/Z^2$，符号 $t$）：$25/25$；R1877-A（成比例分裂恒等式）：$9/9$；R1879-A（割点乘性的精确因式）：$6/6$；R1865-A（五项形与十项形等价）：$6/6$；R1867-A（超加性恒等式，符号）：$2/2$。
**（五）否证门（给出反例即通过）**：D-303（逐壳单分项：$100/120$ 失败）$+$ D-304（F3/F4 $0/40$、行列式表述 $0/40$）$+$ D-305（$\delta\succeq0$ $18/233$、$(BL2)$ $117/233$）$+$ D-306（两图超加性 $55/200$）$+$ D-307（圈因式乘法律 $9/39$）$+$ D-308（$K_4$ 判据 $160/200$ 反例）$+$ D-309（$\kappa$ 判据 $6/21$ 键混合）$+$ D-310（$n=6$ 形态数 $146/220$）$+$ R1903-A（$n=8$ 零例不满足两种已知机制）。
**总计**：正向门 $\mathbf{514\,278+190+1\,089+392}$ 例（末项为代数/恒等式门的加总 $240+83+21+25+9+6+6+2$）**全部零违例**；否证门 $9$ 组均给出显式反例。
**用途**：这是本段全部机检结果的**唯一汇总入口**；任何新会话若要复核，按本表的条目号逐条重跑即可，无需读正文。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1905.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1905 本轮差分**：%d 行 / %d B（相对 R1904 后基线 3559 行 / 758289 B）；增量 $=$ §9.8 的 R1905-A（门账本总表：正向 $515\,949$ 例零违例 $+$ 否证 $9$ 组）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1905-A)** **门账本总表**：$\Delta\succeq0$ 穷举 $514\,278/0$（$n\le6$ 全部图与三元组）；具名稠密端 $190/0$（Petersen 全 $120$ 三元组为新覆盖）；$(BL)$ $1\,089/0$（$n\le9$ 与 $2$-连通归约类）；代数/恒等式门 $392/392$；否证门 $9$ 组（D-303..D-310 $+$ R1903-A）。正向合计 $515\,949$ 例零违例。""")
if 'R1905-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1905（门账本总表）**：正向 $515\,949$ 例零违例 $+$ 否证 $9$ 组；复核入口。"""
if 'R1905（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1905-A**：**门账本总表** —— $\Delta\succeq0$ 穷举 $514\,278/0$；具名稠密端 $190/0$；$(BL)$ $1\,089/0$；代数/恒等式门 $392/392$；否证门 $9$ 组（D-303..D-310 $+$ R1903-A）；正向合计 $515\,949$ 例零违例。作为本段全部机检结果的唯一复核入口。\n')
if 'R1905-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
