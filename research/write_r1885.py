# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1885-A（D-309：粗终端不变量不决定 $K_4$ 因子；`COMPUTATIONAL` no-go）**：R1884-A 登记了一个候选谓词但未验证。本轮检验更一般的命题：$K_4$ 因子的出现是否由**粗终端不变量**
$$\kappa:=\big(\{\deg u,\deg v,\deg w\}\ \text{的多重集},\ \{d(u,v),d(u,w),d(v,w)\}\ \text{的多重集},\ \#(\text{三终端的公共邻点})\big)$$
决定。在 $2$-连通 $n=5$ 的 $2380$ 例上，$\kappa$ 只取 **$21$** 个值，其中 **$6$ 个值同时出现「整除」与「不整除」两种结果**——例如
$$\kappa=\big((2,3,3),(1,1,2),0\big),\quad \big((2,2,3),(1,2,2),1\big),\quad \big((3,3,3),(1,1,2),1\big),\quad \big((3,4,4),(1,1,1),1\big)$$
均为**混合**；其余 $15$ 个值才是纯的（如 $\big((2,2,3),(1,1,2),0\big)$ 恒不整除、$\big((2,2,2),(2,2,2),2\big)$ 恒不整除）。
**结论（D-309）**：$\kappa$ **不决定** $K_4$ 因子的出现；任何「$\Delta$ 的因式由终端度数/距离/公共邻点数决定」的路线**判死**。这也独立地再次印证 R1882-A 的方法学：粗不变量（$\kappa$ 在 $2380$ 例上只 $21$ 个值，与 $\Phi$ 的 $59$ 值同量级）**不足以承载结构**。
**边界刻画**：$K_4$ 因子的判定必须用到**比 $\kappa$ 更细的数据**；由于 $\Delta$ 只依赖五个计数（十个多项式），最自然的更细数据就是 $(c(H),c(H/g))$ 本身——而 R1882-A 已证 $\Phi$（进而 $\Delta$ 的因式）在此之上仍有塌缩。故「因式判据」的方向应先**判定 $\Delta$ 在五计数上的函数是否可分解**，再谈因式。
**门脚本**：$\kappa$ 分桶 $+$ 整除检验（$21$ 个键、$6$ 个混合）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1885.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1885 本轮差分**：%d 行 / %d B（相对 R1884 后基线 3367 行 / 723466 B）；增量 $=$ §9.8 的 R1885-A（D-309：粗终端不变量不决定 $K_4$ 因子，$21$ 键 $6$ 混合）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1885-A / D-309)** 粗终端不变量 $\kappa=(\deg$ 多重集 $,$ 距离多重集 $,$ 公共邻点数$)$ 在 $2380$ 例上只取 $21$ 值、其中 $6$ 值为**混合** ⟹ $\kappa$ 不决定 $K_4$ 因子；「因式由终端度数/距离/公共邻点决定」判死。""")
if 'R1885-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1885（D-309）**：粗终端不变量不决定 $K_4$ 因子（$21$ 键、$6$ 混合）。"""
if 'R1885（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1885-A / D-309**：粗终端不变量 $\kappa$（度数多重集 $+$ 距离多重集 $+$ 公共邻点数）在 $2380$ 例上只取 $21$ 值、$6$ 值为混合 ⟹ $\kappa$ **不决定** $K_4$ 因子；「因式由终端度数/距离/公共邻点决定」判死。\n')
if 'R1885-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
