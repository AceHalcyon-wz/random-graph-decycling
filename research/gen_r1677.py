# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1677_body.txt',encoding='utf-8').read()
ledger=r"""| R1677 | (A4) PF 重叠剖面的高斯塌缩检验与简单/CM 分界量：R1676(iv) 的 $\mathrm{ratio}\approx\sqrt\kappa p_{\mathrm{cent}}$ 被更正为「高斯形状下的质量守恒恒等式」（$c_\kappa=(1-1/\kappa)/2=0.320/0.104$ 对直接拟合 $c=0.360\pm0.025$/$0.119\pm0.008$，偏大 $12\%$），故它只检验高斯性、相对偏差实为 $-12.8\%$…$+2.4\%$（$d=4$，7 点），R1676 的 $2\%$ 是 $n=36$ 单点巧合；**预测性检验**：仅用 $\lvert t\rvert\le3.6$ 的 bin 拟合 $(a,c)$ + 精确独立超几何谱 $w_s$ 预测 $\mathrm{ratio}$，23 点全部为负、相对误差 $-0.4\%$…$-5.2\%$（简单 $d=4$ 均值 $-2.6\%$，随 $n$ 单调改善到 $-1.1\%$），即高斯塌缩复现 $95$–$99\%$ 的二阶矩超量、缺口来自 $\lvert t\rvert>3.6$ 翼部与四次项；剖面拟合残差 rms $0.19$–$0.23$（简单 $d=4$）/$0.06$（简单 $d=3$）/$0.03$（CM $d=3$）$\Rightarrow$ 高斯剖面在 $d=4$ 只是 $20\%$ 量级近似。**四参数形变谱**：简单 $d=4$ $\kappa=2.7815\pm0.0492$（7 点散布 $1.8\%$、无 n-趋势）、$\delta\mu=+0.078$…$+0.110$、$\mathrm{skew}=+0.503$…$+0.557$、中心洞边界 $\lvert t^*\rvert=0.93\pm0.12$；简单 $d=3$ $\kappa=1.2635\pm0.0225$、$\delta\mu=+0.003$…$+0.005$、$\lvert t^*\rvert=0.46\to0.73$ 单调外移；CM $d=3$ $\kappa=1.327\pm0.005$（$G$-无关）、$d=4$ $\kappa=2.32\pm0.43$、$\delta\mu=+0.31$…$+0.49$、$p_s$ 处处 $>1$ 无中心洞 $\Rightarrow$ **简单/CM 的分界量不是 $\kappa$ 而是 $p_s-1$ 的符号（中心洞 vs 处处正相关）**；$K_n=1.0625\to1.0385\to1.026$（$n=12/36/42$） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1950_gauss2.py、r1951_cm_shape.py、r1952_gauss_pred.py、r1946c_moments.py |"""
appendix=r"""| R1677 | 见正文 (i)–(vi)（质量守恒恒等式的推导与 $c_\kappa$ vs $c_{\mathrm{fit}}$ 对照；23 点预测/实测表（简单图与 CM 分列）；四参数形变谱表（$\kappa,\delta\mu,\mathrm{skew},t^*$）；简单/CM 分界量的论证；$K_n$ 序列；R1676(iv) 的两条更正与不受影响条目的清单） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1950_gauss2.py、r1951_cm_shape.py、r1952_gauss_pred.py、logs/r1950_gauss2.json、logs/r1951_cm_shape.json、logs/r1952_gauss_pred.json |"""
append=r""" **R1677 更正/推进**：R1676(iv) 的「$\mathrm{ratio}\approx\sqrt\kappa\,p_{\mathrm{peak}}$ 到 $2\%$」更正为「高斯质量守恒恒等式、实测残差 $\pm14\%$」（$n=36$ 单点巧合）；新增**预测性检验**（形状拟合两参数 + 精确 $w_s$ 预测二阶矩）在 23 点上系统性 $-2\%$（全部同号负，来自 $\lvert t\rvert>3.6$ 翼部），并把形变参数扩到 $(\kappa,\delta\mu,\mathrm{skew},t^*)$ 四元组；**简单图/CM 的分界量是 $p_s-1$ 的符号（中心洞 vs 处处正相关）而非 $\kappa$**（简单 $d=4$ 的 $\lvert t^*\rvert=0.93\pm0.12$、CM 侧无 $t^*$）。对 (B)：$\kappa$ 与 $\mathrm{skew}$ 只有 $O(1/\sqrt n)$ 漂移，(B) 的指数内容集中在 $p_{\mathrm{cent}}$（$d=4$：$0.543$–$0.640$）与洞宽 $t^*$。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1677（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1677 | (A4') and appendix.startswith('| R1677 | 见正文')
open('research/r1677_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
