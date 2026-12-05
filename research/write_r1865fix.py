# -*- coding: utf-8 -*-
import io, os, shutil, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOC = os.path.join(ROOT, '随机图去环数.md'); AG = os.path.join(ROOT, 'AGENT.md')
BAK = os.path.join(ROOT, 'logs', 'backups')
s = io.open(DOC, encoding='utf-8').read()
o1 = r'''**R1865-A（$\Phi$ 的四项形；`PROVED`-一行）**：把 R1863-A 的十项展开按「$G/g$ 侧计数」重新分组：
$$\Phi=e\,(A+B+B'+2E)+E\,(b+b')-a\,(D-E)-A\,d,$$
其中大写为 $c(H)$、小写为 $c(H/g)$，$e=[E](H/g)$、$a=[A](H/g)$、$d=[D](H/g)$、$b,b'$ 同。**证明**：原式 $\Phi=Bb'+bB'+Be+bE+B'e+b'E+2Ee+Ae+aE-Ad-aD$ 中，含 $e$ 的项为 $Be+bE+B'e+b'E+2Ee+Ae+aE$ 需按 $a$–$e$ 拆开；逐项归并即得（等价写法：$\Phi=eZ+E(b+b')-(D-E)(e+a)-Ad$，因 $A+B+B'+2E=Z-(D-E)$）。'''
n1 = r'''**R1865-A（$\Phi$ 的五项形 $+$ 勘误；`PROVED`-一行 $+$ sympy 恒等式校验）**：把 R1863-A 的十项展开按「$G/g$ 侧计数」重新分组得**五项形**
$$\Phi=e\,Z(H)+C_{uv}(H)\,b'+C_{vw}(H)\,b-(D-E)\,(e+a)-A\,d,$$
其中大写为 $c(H)$、小写为 $c(H/g)$（$a,b,b',e,d$ 依次为 $A,B,B',E,D$ 在 $H/g$ 中的计数），$Z(H)=A+B+B'+E+D$、$C_{uv}(H)=B+E$、$C_{vw}(H)=B'+E$。**证明**：原式 $\Phi=Bb'+bB'+Be+bE+B'e+b'E+2Ee+Ae+aE-Ad-aD$ 分组为
$$\Phi=\underbrace{e(A+B+B'+2E)}_{e\cdot(Z-(D-E))}+E(b+b')+Bb'+bB'-a(D-E)-Ad,$$
再用 $Bb'+bB'+E(b+b')=(B+E)b'+(B'+E)b$ 即得五项形。**勘误（本轮自查）**：初稿曾把该式写成「四项形」$\Phi=e(A+B+B'+2E)+E(b+b')-a(D-E)-Ad$，**漏掉 $Bb'+bB'$ 块**；$C_5$ 工作例恰有 $b=b'=0$，故当时未被发现。sympy 符号校验（$10$ 个独立符号）给出残差恰为 $Bb'+bB'$，已改正；五项形残差为 $0$。'''
assert s.count(o1) == 1
s = s.replace(o1, n1, 1)
o2 = '（i）十项压到四项'
n2 = '（i）十项压到五项'
assert s.count(o2) == 1
s = s.replace(o2, n2, 1)
o3 = '|（i）十项压到五项'
stamp = time.strftime('%Y%m%d_%H%M%S')
shutil.copyfile(DOC, os.path.join(BAK, '随机图去环数_%s_pre_r1865fix.md' % stamp))
io.open(DOC, 'w', encoding='utf-8', newline='\n').write(s)
a = io.open(AG, encoding='utf-8').read()
o4 = r"""**(R1865-A)** $\Phi=e(A+B+B'+2E)+E(b+b')-a(D-E)-Ad$（十项压四项）；负部是 $A$–$D$ 的**两笔**（$a(D-E)$ 与 $Ad$），正部为 $e\cdot Z$ 型，与三事件形同构但不能直接 AM–GM（$D-E$ 变号）。"""
n4 = r"""**(R1865-A)** $\Phi=eZ(H)+C_{uv}(H)b'+C_{vw}(H)b-(D-E)(e+a)-Ad$（十项压五项；`PROVED` $+$ sympy 校验）。**勘误**：初稿的四项形漏掉 $Bb'+bB'$ 块（$C_5$ 例 $b=b'=0$ 未暴露），残差 $Bb'+bB'$，已改正。负部为 $A$–$D$ 两笔，不可直接 AM–GM（$D-E$ 变号）。"""
assert a.count(o4) == 1
a = a.replace(o4, n4, 1)
io.open(AG, 'w', encoding='utf-8', newline='\n').write(a)
d = 'C:/Users/15272/.qoder-cn/projects/D--Users-15272-Desktop-AI4MATH/memory/workbuddy-daily-2026-10-29.md'
m = io.open(d, encoding='utf-8').read()
o5 = r"""- **R1865-A**：$\Phi=e(A+B+B'+2E)+E(b+b')-a(D-E)-Ad$（四项形）；负部为 $A$–$D$ 两笔。"""
n5 = r"""- **R1865-A**：$\Phi=eZ(H)+C_{uv}(H)b'+C_{vw}(H)b-(D-E)(e+a)-Ad$（五项形；`PROVED` $+$ sympy 校验）。**勘误**：四项形漏 $Bb'+bB'$（$C_5$ 例 $b=b'=0$ 未暴露），已改正。"""
assert m.count(o5) == 1
m = m.replace(o5, n5, 1)
io.open(d, 'w', encoding='utf-8').write(m)
print('fixed; lines', s.count('\n') + 1, 'bytes', len(s.encode('utf-8')), 'pipes', s.count('|'), 'VT', s.count(chr(11)), 'CR', s.count(chr(13)))
