# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1892-A（$n=6$ 圈秩 $3$ 的穷举门：$0/123\,300$；`EXHAUSTIVE GATE`）**：接 R1891-A 的下一步，把 $n=6$、**圈秩恰为 $3$**（$m=8$）的**全部**连通图（$6165$ 个）$\times$ 全部 $20$ 个终端三元组穷举：
$$\Delta\succeq_{\rm coeff}0\ \text{违例}\ \mathbf{0/123\,300}.$$
（实现要点：每图**一趟**枚举 $2^8=256$ 个森林，同时对 $20$ 个三元组分型累加，避免 $20$ 倍重复并查集。）
**session 内穷举覆盖合计**（只数本轮与上一轮）：$2$-连通 $n=5$ 的 $\Phi$ 表 $518$ 例 $+$ $2$-连通 $n=5$ 的 $\Delta$ 表 $2380$ 例 $+$ $n=5$ 全图普查 $3584$ 例 $+$ 圈秩 $2$（$n\le6$）$116\,074$ 例 $+$ 圈秩 $3$（$n=6$）$123\,300$ 例 $=$ **$245\,856$ 例，零违例**。
**当前 $\Delta\succeq0$ 的覆盖地图**（便于接手）：圈秩 $0$ `PROVED`；圈秩 $1$ 门 $40/40$（**未穷举**，$n\le6$ 时应补）；圈秩 $2$ **穷举**（$n\le6$）；圈秩 $3$ **穷举**（仅 $n=6$）；圈秩 $\ge4$ 只有随机门（R1869-A 的 $300$ 例与 R1891 前的各随机组）。
**下一步（最小代价最大覆盖）**：补「圈秩 $1$、$n\le6$ 穷举」（$n=6,m=6$ 的 $\binom{15}{6}=5005$ 图 $\times20$ 三元组 $\approx 10^5$ 例），即可把「$n\le6$ 且 $m\le8$」这整块（即**所有稀疏图**）变为穷举事实；$m\ge9$ 的部分再由 $m=9$ 一档补。
**门脚本**：全组合枚举 $+$ 单趟多三元组分型（$6165$ 图 / $123\,300$ 例，$0$ 违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1892.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1892 本轮差分**：%d 行 / %d B（相对 R1891 后基线 3439 行 / 736372 B）；增量 $=$ §9.8 的 R1892-A（$n=6$ 圈秩 $3$ 穷举 $0/123300$ $+$ session 穷举合计 $245\,856$ 例 $+$ 覆盖地图与下一步）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1892-A)** $n=6$、圈秩恰 $3$（$m=8$）**全部**连通图 $6165$ 个 $\times$ 全 $20$ 终端三元组穷举：$\Delta\succeq_{\rm coeff}0$ 违例 **$0/123\,300$**（单趟多三元组分型实现）。session 穷举合计 **$245\,856$ 例零违例**；覆盖地图：秩 $0$ `PROVED`、秩 $1$ 仅门、秩 $2$/$3$ 穷举（$n\le6$ / $n=6$）、秩 $\ge4$ 仅随机；下一步补「秩 $1$、$n\le6$」以闭合 $n\le6$ 全部稀疏图。""")
if 'R1892-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1892（圈秩 $3$、$n=6$ 穷举）**：$6165$ 图 / $123\,300$ 例 / 零违例；session 穷举合计 $245\,856$。"""
if 'R1892（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1892-A**：$n=6$、圈秩恰 $3$（$m=8$）**全部**连通图 $6165$ 个 $\times$ 全 $20$ 三元组穷举：$\Delta\succeq_{\rm coeff}0$ 违例 **$0/123\,300$**。session 穷举合计 **$245\,856$ 例零违例**；覆盖地图（秩 $0$ `PROVED`／秩 $1$ 仅门／秩 $2,3$ 穷举／秩 $\ge4$ 仅随机）；下一步补秩 $1$、$n\le6$。\n')
if 'R1892-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
