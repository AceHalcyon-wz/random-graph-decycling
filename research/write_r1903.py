# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1903-A（$n=8$ 的零例**不**由四分量比例解释：零机制至少三种；`COMPUTATIONAL` no-go）**：R1902-A 在 $2$-连通 $n=6..8$ 的 $70$ 例中找到 $2$ 个零例，本轮追查其机制。两例的计数（$H/g$ 侧，$a,b,b',e,d$）为
$$n=8,\ g=(0,6),\ (u,v,w)=(2,6,3):\ a=12t^4+24t^3+19t^2+7t+1,\ b=18t^5+\cdots,\ b'=22t^5+\cdots,\ e=0,\ d=33t^6+\cdots;$$
$$n=8,\ g=(1,5),\ (u,v,w)=(2,1,6):\ a=38t^4+57t^3+33t^2+9t+1,\ b=57t^5+\cdots,\ b'=80t^5+\cdots,\ e=0,\ d=120t^6+\cdots.$$
**逐条核对 R1876-A 的四分量比例**（$b=ta$、$b'=ta$、$d=t^2a$）：两例**全部不成立**（例如第 $1$ 例 $t\,a=12t^5+24t^4+19t^3+7t^2+t\ne b$）。同时 R1877-A 的**成比例**（$c'=\lambda c$）亦不成立（$e=0$ 而 $E_H\ne0$，$\lambda=0$ 与 $a\ne0$ 矛盾）。
**结论（零机制至少三种，且第三种仍未刻画）**：（i）R1876-A 的**终端局部因子化**（型只由两条边决定 $\Rightarrow$ 五型计数同乘一个 $Z'$）；（ii）R1877-A 的**全向量成比例**（$c'=\lambda c$，$9/143$ 罕见）；（iii）本轮 $n=8$ 的**新机制**——既非（i）亦非（ii），且 $e=0$、$a\ne0$，故 $\Phi=C_{uv}b'+C_{vw}b-Wa-Ad=0$ 必由四个**不同**多项式之间的非线性抵消实现。**这是零集刻画仍未完成的直接证据**，与 R1876-A 的「弦避开终端邻域」判据不覆盖 $n\ge8$ 的事实一致。
**意义**：任何"零集 $=$ 某判据"的断言在 $n\le7$ 之外**不安全**；统一恒等式若走"先分类零集"的路线会立即失败（与 D-310 同型）。
**门脚本**：复现 R1902-A 的采样（seed $1902$）并打印零例的全部五型计数。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1903.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1903 本轮差分**：%d 行 / %d B（相对 R1902 后基线 3541 行 / 754889 B）；增量 $=$ §9.8 的 R1903-A（$n=8$ 零例不由四分量比例解释；零机制至少三种）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1903-A)** $n=8$ 的 $2$ 个零例**不**满足 R1876-A 的四分量比例（$b=ta$ 等三条全假）亦不满足 R1877-A 的成比例 ⟹ **零机制至少三种**（终端局部因子化／全向量成比例／$n=8$ 的新机制），第三种未刻画；「零集 $=$ 某判据」在 $n\ge8$ 不安全。""")
if 'R1903-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1903（零机制三种）**：$n=8$ 零例不满足四分量比例与成比例；第三种机制未刻画。"""
if 'R1903（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1903-A**：$n=8$ 的 $2$ 个零例**不**满足四分量比例（$b=ta$ 等全假）与成比例 ⟹ **零机制至少三种**（R1876-A 终端局部因子化／R1877-A 全向量成比例／$n=8$ 新机制未刻画）；「零集 $=$ 判据」在 $n\ge8$ 不安全（与 D-310 同型）。\n')
if 'R1903-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)), 'dollars', s.count('$$'))
