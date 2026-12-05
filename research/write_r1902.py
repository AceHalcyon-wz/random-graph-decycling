# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1902-A（$(BL)$ 在归约类（$2$-连通 $H$）上的门；`GATE`）**：由 R1879-A（割点乘性），$(BL)$ **只需**在 $2$-连通的 $H$ 上验证；但此前的 $(BL)$ 门（R1861-A/R1862-A/R1866-A/R1899-A）**未按 $2$-连通性筛选**。本轮补这一筛选：$n\in\{6,7,8\}$、$2$-连通（无割点）、$m\in[n,n+3]$、$g$ 至多一端为终端、终端随机——**$70$ 例，$\Phi<0$ 违例 $0$**，其中 $\Phi\equiv0$ 有 **$2$** 例。
**两条读法**：（i）$(BL)$ 在**归约类**上同样成立，且**零例存在**——说明 $2$-连通层的紧性不是"割点结构的产物"，真正的等式机制（R1877-A 的四分量比例、R1876-A 的因子化）在 $2$-连通层也会触发；（ii）$70$ 例里只有 $2$ 例为零（$2.9\%$），远低于 $n=5$ 全图普查的 $22.8\%$（R1878-A）与 $2$-连通 $\Phi$ 表的 $30/518$（R1880-A）——故**归约到 $2$-连通把"零例"的比例大幅压低**，这与"零例主要来自割点/路状结构"的直觉一致。
**门脚本**：$2$-连通筛选 $+$ 随机 $g$/$u,v,w$ $+$ 五项形计算（$70$ 例零违例）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1902.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1902 本轮差分**：%d 行 / %d B（相对 R1901 后基线 3535 行 / 753555 B）；增量 $=$ §9.8 的 R1902-A（$(BL)$ 在 $2$-连通归约类上的门：$70$ 例零违例、$2$ 例零）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1902-A)** $(BL)$ 在**归约类**（$2$-连通 $H$，$n=6..8$、$m\in[n,n+3]$）上的门：$70$ 例零违例、**$2$ 例零**（$2.9\%$，远低于 $n=5$ 全图的 $22.8\%$）⟹ 零例主要来自割点/路状结构，$2$-连通层仍可为零（机制 $=$ R1877-A 的四分量比例）。""")
if 'R1902-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1902（$(BL)$ 在 $2$-连通类）**：$70$ 例零违例、$2$ 例零（$2.9\%$）。"""
if 'R1902（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1902-A**：$(BL)$ 在**归约类**（$2$-连通 $H$，$n=6..8$）上的门：$70$ 例零违例、$2$ 例零（$2.9\%$，远低于 $n=5$ 全图 $22.8\%$）⟹ 零例主要来自割点/路状结构；$2$-连通层仍可为零（机制 $=$ R1877-A 四分量比例）。\n')
if 'R1902-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
