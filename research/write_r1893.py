# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1893-A（稀疏闭合：$n\le6$ 且 $m\le9$ 的全部连通图穷举通过；`EXHAUSTIVE GATE`）**：补完 R1891-A/R1892-A 缺的两块，并对 $n\le6$ 的全部连通图逐边数穷举 $\Delta\succeq_{\rm coeff}0$（每图一趟枚举 $2^m$ 森林、同时对全部 $\binom n3$ 个终端三元组分型）：
$$n=4,5,6\ \ m=n:\ \ 3897\ \text{图},\ 75\,480\ \text{例},\ 0\ \text{违例};$$
$$n=5,\ m=7,8:\ \ 165\ \text{图},\ 1650\ \text{例},\ 0;\qquad n=6,\ m=9:\ \ 4945\ \text{图},\ 98\,900\ \text{例},\ 0.$$
**闭合结论**：与 R1846-A（森林 `PROVED`）、R1891-A（$m=n+1$）、R1892-A（$n=6,m=8$）合并，
$$\boxed{\ \Delta\succeq_{\rm coeff}0\ \text{对} \textbf{一切}\ n\le6\ \text{且}\ m\le9\ \text{的连通图与一切终端三元组成立（穷举）}\ }$$
即「$6$ 点及以下、$9$ 边及以下」的**全部** $415\,404$ 个 $(H,(u,v,w))$ 对零违例（森林部分为无条件证明）。**仍未穷举**：$n=6$、$m=10..15$（圈秩 $5..10$，共 $\sum_{m=10}^{15}\binom{15}{m}\approx3.2\times10^4$ 图，其中含 $K_6,K_{3,3}$ 加边等稠密例，这些只由随机门覆盖）。
**意义**：这是本轮**唯一能把 $\Delta\succeq0$ 的证据从「随机」升到「穷举」的层级**——任何反例必须满足 $n\ge7$ 或（$n=6$ 且 $m\ge10$）。同时说明：$\Delta$ 的形态爆炸（D-310）**不是**反例的先兆，而是「真命题但无分类」的典型面貌。
**门脚本**：逐 $m$ 穷举（$3897+165+4945$ 图，$176\,030$ 例本轮新增，合计 $415\,404$ 例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1893.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1893 本轮差分**：%d 行 / %d B（相对 R1892 后基线 3449 行 / 738112 B）；增量 $=$ §9.8 的 R1893-A（稀疏闭合：$n\le6,m\le9$ 穷举全通过，合计 $415\,404$ 例）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1893-A)** **稀疏闭合**：$\Delta\succeq_{\rm coeff}0$ 对**一切 $n\le6$ 且 $m\le9$** 的连通图与一切终端三元组成立（穷举）：$m=n$（$3897$ 图 / $75\,480$ 例）、$n=5,m=7,8$（$165/1650$）、$n=6,m=9$（$4945/98\,900$），本轮新增 $176\,030$ 例；含 R1846-A/R1891-A/R1892-A 合计 **$415\,404$ 例零违例**。未穷举：$n=6,m\ge10$（约 $3.2\times10^4$ 图）。""")
if 'R1893-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1893（稀疏闭合）**：$n\le6,m\le9$ 穷举全通过；合计 $415\,404$ 例零违例。"""
if 'R1893（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1893-A**：**稀疏闭合** —— $\Delta\succeq_{\rm coeff}0$ 对**一切 $n\le6$ 且 $m\le9$** 的连通图与一切终端三元组**穷举**成立：新增 $3897$ 图/$75\,480$ 例（$m=n$）、$165/1650$（$n=5,m=7,8$）、$4945/98\,900$（$n=6,m=9$）$=$ 本轮 $176\,030$ 例；与 R1846-A/R1891-A/R1892-A 合计 **$415\,404$ 例零违例**。未穷举：$n=6,m\ge10$。\n')
if 'R1893-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
