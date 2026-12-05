# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1679_body.txt',encoding='utf-8').read()
ledger=r"""| R1679 | (A4) 重叠谱的**平坦矩对偶**：对任意集族 $\mathcal F\subseteq\binom{[n]}k$、任何 $0\le j\le k$ 有逐图恒等式 $\sum_s\binom sjN_s=\sum_{\lvert U\rvert=j}Y_U^2$（$Y_U=\#\{A\in\mathcal F:U\subseteq A\}$；左边数 $(A,A',U)$、固定 $U$ 得 $Y_U^2$ 对），于是定义**色散阶梯** $R_j=\sum_s\binom sj\rho_s/\left(\binom kj^2/\binom nj\right)=\sum_{\lvert U\rvert=j}\mathbb EY_U^2/\sum_{\lvert U\rvert=j}(\mathbb EY_U)^2$，由 Cauchy–Schwarz **$R_j\ge1$ 严格**（等号 $\iff$ 各 $\mathbb EY_U$ 相等），且 $R_j-1$ 为 $j$-平坦计数的平均相对方差；端点精确：$R_0=\mathrm{ratio}$、$R_1-1=\sum_v\mathrm{Var}(X_v)/(\sum_v\mathbb EX_v)^2$（顶点度相对色散）、$R_k=\binom nk/\mathbb EX$ $\Rightarrow$ **(B) 恰是这条阶梯的第 $0$ 级**，谱与阶梯互为二项变换 $\sum_s(1+z)^s\rho_s=\sum_jz^jR_j\binom kj^2/\binom nj$。实测 $27$ 点（$j=0..5$）：$R_j$ 对**每个**测点随 $j$ 单调增（$27/27$）；简单 $d=4$ $n=36$ 为 $1.03852/1.04358/1.06227/1.09859/1.15830/1.24989$、$n=12$ 为 $1.06253/1.08195/1.15550/1.33350/1.72694/2.61422$、$n=42$ 为 $1.03447/1.03850/1.05391/1.08354/1.13130/1.20280$；简单 $d=3$ 极平（$n=24$：$1.00650/\dots/1.02963$；$n=12$：$1.00532/\dots/1.07167$）；CM $d=4$ 最陡（$n=24$：$2.05118/\dots/3.35725$；$n=12$：$1.83062/\dots/5.07296$）、CM $d=3$ 为 $1.16787/\dots/1.21799$。**严格推论**：$R_1\ge1$ 给 $\mathbb E_\rho[s]\ge(k^2/n)/\mathrm{ratio}$（二阶矩超量不能靠重叠下移实现），实测上移 $\Delta$：简单 $d=4$ $+0.070$…$+0.110$（相对 $+0.4\%$–$+1.2\%$）、CM $d=4$ $+0.099$…$+0.492$（$+0.7\%$–$+4.3\%$）、简单 $d=3$ $+0.003$…$+0.005$、CM $d=3$ $+0.044$…$+0.065$ $\Rightarrow$ 几何切片与 R1678 的 s-空间翼部分解严格相容 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1954_flatmom.py、r1934_olap_hq.py、r1937b_cm_olap.py、r1945_prof.py |"""
appendix=r"""| R1679 | 见正文 (i)–(vi)（对偶恒等式的三行证明与 $j=0,1,k$ 三端点；色散阶梯的定义、Cauchy–Schwarz 下界与 $R_j-1$ 的方差读法；谱-阶梯二项变换恒等式；$27$ 点 $R_0..R_5$ 全表与单调性统计；$\mathbb E_\rho[s]\ge(k^2/n)/\mathrm{ratio}$ 的推导与上移量 $\Delta$ 表；简单 $d=4$/$d=3$/CM 三族陡度对比与对 (B) 的尺度分解） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1954_flatmom.py、logs/r1954_flatmom.json |"""
append=r""" **R1679 推进**：对任意集族给出平坦矩对偶 $\sum_s\binom sjN_s=\sum_{\lvert U\rvert=j}Y_U^2$，从而 $(B)$ 成为**色散阶梯** $R_j\ge1$（Cauchy–Schwarz 严格）的第 $0$ 级（$R_0=\mathrm{ratio}$、$R_1-1$ 为顶点度相对色散、$R_k=\binom nk/\mathbb EX$），谱与阶梯互为二项变换；$27$ 点实测 $R_j$ 随 $j$ 单调（$27/27$），简单 $d=4$ 的超量在 $j=3$ 处达 $R_0-1$ 的 $2.6$ 倍（近对角簇的尺度签名），$d=3$ 阶梯几乎水平；严格推论 $\mathbb E_\rho[s]\ge(k^2/n)/\mathrm{ratio}$（超量必伴平均重叠上移，实测简单 $+0.07$–$+0.11$、CM $+0.10$–$+0.49$）。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1679（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1679 | (A4') and appendix.startswith('| R1679 | 见正文')
open('research/r1679_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
