# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
RM = os.path.join(ROOT, 'research', 'README.md'); BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
anchor = '**R1789 对抗审查（顶刊审稿人视角，只写增量）**'
assert s.count(anchor) == 1
b = r'''**R1871-A（路族的 $(BL)$ 闭式：圈的森林多项式之平方；`CONJECTURE`-门 $35/35$）**：设 $H=P_n$ 为路（边 $i\sim i+1$），终端 $(u,v,w)=(0,1,n-1)$，弦 $g=(0,j)$（$2\le j\le n-1$）。记圈的森林多项式 $Z(C_k)=(1+t)^k-t^k=\sum_{i<k}\binom{k}{i}t^i$（即 $Z(C_2)=1+2t$、$Z(C_3)=1+3t+3t^2$、$Z(C_4)=(1+2t)(1+2t+2t^2)$、$Z(C_5)=1+5t+10t^2+10t^3+5t^4$）。则**所有 $n\le10$ 的 $35$ 个 $(n,j)$ 上**
$$\Phi\big(P_n;(0,j)\big)=\big[t(1+t)\big]^{\,n-1-j}\cdot Z(C_{j-1})^{2}.$$
**核对表（$n=6$）**：$\Phi(0,2)=t^3(1+t)^3$（$Z(C_1)=1$）；$\Phi(0,3)=t^2(1+t)^2(1+2t)^2$；$\Phi(0,4)=t(1+t)(1+3t+3t^2)^2$；$\Phi(0,5)=Z(C_4)^2$。**三条读法**：（i）该族上 $(BL)$ 是**精确平方**，故 $\succeq0$ 平凡——这解释了 R1870-A 的平方律并把它升为闭式；（ii）因子的**圈来源**明确：弦 $(0,j)$ 与路的 $0$–$j$ 段构成 $j$-圈，而 $\Phi$ 恰取**$(j-1)$-圈的森林多项式平方**（差一圈，来自 $g$ 与被跨越的首边之差）；（iii）**其它终端配置**（$P_6/P_7$ 上的 $(0,1,2)$、$(0,2,n-1)$、$(1,2,n-1)$）也全部是「$t$ 幂 $\times$ $(1+t)$ 幂 $\times$ $Z(C_k)$ 的偶次幂」之积，例如 $P_7,(0,2,6)$：$j=4$ 给 $t^2(1+t)^2(1+2t)^4$；$P_6,(0,1,2)$：$j=3,4,5$ 给 $t(1+t)^5,\ t^2(1+t)^4,\ t^3(1+t)^3$（纯单幂，无圈因子）。故**在路族上 $\Phi$ 属于由 $\{t,\,(1+t),\,Z(C_k)^2\}$ 生成的乘法锥**（$1$ 在 $P_6,(0,1,2)$ 的 $j=3$ 例上出现：$\Phi=t(1+t)^5$，正性由单幂保证）。
**猜想（供接手）**：一般 $H,g$ 上 $\Phi$ 落在由 $\{t,(1+t),Z(C_k)^2\}$ 生成的**加法/乘法锥**内；若成立，$(BL)$ 即证，$(M1)\succeq$ 与 Kahn $k=2$ 随之。**反证窗口**：找一个 $\Phi$ 不能被该锥表示的例（$n\le10$ 已 $0$ 反例，但未逐例做锥判定，只做了因式分解观察）。
**门**：`r1871_path_formula.py`（$n=4..10$ 全 $j$，$35/35$ 与闭式逐项相等；另有 $P_6,P_7$ 四种终端配置的因式表）。

'''
s = s.replace(anchor, b + anchor, 1)
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1871.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
diff = ('\n\n**R1871 本轮差分**：%d 行 / %d B（相对 R1870 后基线 3230 行 / 693832 B）；增量 $=$ §9.8 的 R1871-A（路族 $(BL)$ 闭式 $[t(1+t)]^{n-1-j}Z(C_{j-1})^2$，门 $35/35$）；无删减。\n'
        % (s.count('\n') + 1, len(s.encode('utf-8'))))
s = s.rstrip('\n') + diff
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read(); lines = a.split('\n')
k = [i for i,l in enumerate(lines) if l.startswith('12. ')][0]
add = (r"""**(R1871-A)** 路族闭式 `CONJECTURE`-门 $35/35$（$n\le10$）：$H=P_n$、终端 $(0,1,n-1)$、弦 $(0,j)$ 时 $\Phi=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$，$Z(C_k)=(1+t)^k-t^k$；其它终端配置亦为 $t$ 幂 $\times(1+t)$ 幂 $\times Z(C_k)$ 偶次幂。猜想：一般 $\Phi$ 属于该乘法/加法锥。""")
if 'R1871-A' not in lines[k]:
    lines[k] = lines[k].rstrip() + add
    io.open(AG, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
r = io.open(RM, encoding='utf-8').read()
ent = r"""\n**R1871（路族闭式）**：`r1871_path_formula.py`（$35/35$ 闭式核对 $+$ 四种终端配置因式）。"""
if 'R1871（' not in r:
    r = r.rstrip('\n') + ent
    io.open(RM, 'w', encoding='utf-8', newline='\n').write(r)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
addm = ('\n- **R1871-A**：路族 $(BL)$ 闭式 $\Phi(P_n;(0,j))=[t(1+t)]^{n-1-j}Z(C_{j-1})^2$（$Z(C_k)=(1+t)^k-t^k$），门 $35/35$（$n\le10$）；其它终端配置亦为「$t$ 幂 $\times(1+t)$ 幂 $\times Z(C_k)$ 偶次幂」。猜想：一般 $\Phi$ 在该锥内。\n')
if 'R1871-A' not in m:
    m = m.rstrip('\n') + addm + '\n'
    io.open(d, 'w', encoding='utf-8').write(m)
print('done; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
