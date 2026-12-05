# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1872-A（D-307：圈因式乘法律在路族外失效；`COMPUTATIONAL` no-go）**：R1871-A 的路族闭式提示一个「乘法律」猜想：$\Phi$ 的全部不可约因式都属于 $\{t,\ (1+t)\}\cup\{\text{某个 }Z(C_k)\ (k\ge2)\text{ 的因式}\}$（注意 $Z(C_k)=(1+t)^k-t^k=\prod_{d\mid k,\,d>1}\Phi_d(1+t,t)$，即其不可约因式恰为分圆多项式在 $(1+t,t)$ 处的取值）。**答：假**。随机 $39$ 个非零例中只有 **$9/39$** 满足；反例的不可约因式（均带非负系数，故不是「负系数」问题）：
$$5t^2+4t+1;\quad 3t^3+4t^2+3t+1;\quad 11t^4+19t^3+15t^2+6t+1;\quad 400t^5+629t^4+424t^3+150t^2+27t+2;\quad 750t^5+1055t^4+634t^3+198t^2+31t+2 .$$
（例：$n=6$、$7$ 条边、$g=(0,3)$、终端 $(4,2,5)$ 给出末二式之首；$n=7$、$10$ 条边、$g=(1,3)$、终端 $(6,3,4)$ 给出第 $2,3$ 式。）
**结论**：R1871-A 的平方/圈因式结构是**路族与星族的偶然现象**，不能作为一般 $(BL)$ 的机制。**但**：本否证只打掉「乘法律」，**不**触及 R1871-A 末尾的**加法–乘法锥**猜想（和式的因式不受此约束）。故锥猜想仍开放，但**验证方式必须改成锥隶属判定（整数规划/LP）**，不能再用因式分解。**方法学教训**：因式分解只能证明「结构存在」，不能证明「结构不存在于一般情形」以外的任何正面命题——这条与 R1766-A 的「平方形态只在树/圈」同型，故把「平方/圈因式 = $(BL)$ 的机制」列入**已排除**。
**门**：圈因式测试（$39$ 个非零例，$9/39$；$5$ 个反例因式已列）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1872.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1872 本轮差分**：%d 行 / %d B（相对 R1871 后基线 3238 行 / 696063 B）；增量 $=$ §9.8 的 R1872-A（D-307 圈因式乘法律否证）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1872-A / D-307)** 圈因式**乘法律**假（$9/39$；反例因式 $5t^2+4t+1$、$3t^3+4t^2+3t+1$、$11t^4+19t^3+15t^2+6t+1$、两条 $5$ 次式），故 R1871-A 的平方/圈结构是路族与星族的偶然现象；锥猜想未被否证但须改用锥隶属判定验证。""")
if 'R1872-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1872（D-307 圈因式否证）**：因式测试（$9/39$；五个反例因式）。"""
if 'R1872（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1872-A / D-307**：圈因式**乘法律**假（$9/39$；反例因式 $5t^2+4t+1$、$3t^3+4t^2+3t+1$、$11t^4+19t^3+15t^2+6t+1$ 及两条 $5$ 次式）⟹ R1871-A 的平方结构是路/星族的偶然现象；锥猜想须改用锥隶属判定。\n')
if 'R1872-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
