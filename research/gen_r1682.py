# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1682_body.txt',encoding='utf-8').read()
ledger=r"""| R1682 | (A4) **二阶矩的扇区分解**：恒等式 $\mathrm{ratio}-1=\mathrm{ex}_{11}+\mathrm{ex}_{12}+\mathrm{ex}_{22}$（把 $X_{\mathrm{pf}}=X_1+X_m$ 按 $c(A)=1$ 与 $c(A)\ge2$ 拆分，逐点闭合 $10^{-5}$）；简单图侧 $9$ 点：连通扇区亚比率 $R_{11}=1.0988$ 降到 $1.0716$（$d=4$，缓降）、多分量亚比率 $R_{mm}=4.54$ 降到 $1.23$（强过散但 $\mathbb EX_m\ll\mathbb EX$）、扇区相关 $\rho_x=0.621$ 升到 $0.923$；$\mathrm{ex}_{12}<0$ 在 $9/9$ 点成立（$d=4$ 吃掉 $\mathrm{ex}_{11}$ 的 $26\%$ 至 $39\%$、$d=3$ 吃掉 $74\%$ 至 $99\%$，故 $d=3$ 净超量几乎全由 $\mathrm{ex}_{22}$ 承担，与 R1626 的 $d=3$ 常数律 $0.0077$ 相容）；$(R_{11}-1)\sqrt n=0.354\pm0.017$ 对净 $(\mathrm{ratio}-1)\sqrt n=0.226\pm0.010$ 给扇区混合因子 $0.64\pm0.04$（与 R1621 的 $0.683$ 一致）；环保持分类（位掩码精确判定 $A$ 的唯一环集 $\subseteq A\cap A'$）显示 $(1,1)$ 离对角对中两侧环完整保留仅 $0.018$ 至 $0.024$（$d=4$）与 $0.055$ 至 $0.091$（$d=3$）$\Rightarrow$ 二阶矩主体是森林-森林重叠（修正 R1681 纲领权重）；环长幂律 $\bar\ell=1.790\,n^{0.344}$（$d=4$）与 $1.788\,n^{0.386}$（$d=3$）更正 R1681 的 $O(\log n)$ 说法，外推 $n=100$ 时 $\bar\ell\approx8.7$、森林份额 $\approx0.87$；据此把 (B) 收窄为 (B1) $R_{11}\le K_1$ 这一硬核 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1965_msec.py、r1966_analyze.py |"""
appendix=r"""| R1682 | 见正文 (i)–(viii)（扇区恒等式的推导（按有序对扇区归并 $X^2$ 并减去 $(\mathbb EX_1+\mathbb EX_m)^2$ 的展开）；简单侧 $9$ 点扇区表全量（$R_{11}$、$\rho_x$、$R_{mm}$、$\mathrm{ex}_{11}/\mathrm{ex}_{12}/\mathrm{ex}_{22}$ 与净 $\mathrm{ratio}-1$）；$d=3$ 的 $n=20/24$ 两点重尾说明；混合因子的两种口径（$0.64\pm0.04$ 与 $0.72\pm0.04$）；环保持分类的操作定义、份额表与条件平均重叠 $\langle s\rangle$ 表；环长幂律拟合的五点/四点残差；由 (i) 导出 (B1)(B2)(B3) 并定位硬核；脚本、日志与 json 清单） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜logs/r1965_msec.json |"""
append=r""" **R1682 推进**：把 (B) 的二阶矩按扇区严格分解 $\mathrm{ratio}-1=\mathrm{ex}_{11}+\mathrm{ex}_{12}+\mathrm{ex}_{22}$（连通单圈、混合、多分量三段，逐点闭合 $10^{-5}$）；简单侧 $9$ 点实测连通扇区亚比率 $R_{11}=1.0988$ 降到 $1.0716$（$d=4$ 缓降），而多分量亚比率 $R_{mm}$ 由 $4.54$ 降到 $1.23$、扇区相关 $\rho_x$ 由 $0.621$ 升到 $0.923$；关键读数是 $\mathrm{ex}_{12}<0$ 恒成立（$d=4$ 吃掉 $\mathrm{ex}_{11}$ 的 $26\%$ 至 $39\%$，$d=3$ 吃掉 $74\%$ 至 $99\%$，故 $d=3$ 净超量几乎全由 $\mathrm{ex}_{22}$ 承担，与 R1626 的 $d=3$ 常数律 $0.0077$ 相容）；$(R_{11}-1)\sqrt n=0.354\pm0.017$ 对净 $0.226\pm0.010$ 给出扇区混合因子 $0.64\pm0.04$，独立复现 R1621 的 $0.683$；用位掩码精确判定「环完整保留」，发现 $(1,1)$ 离对角对中两侧环都保留仅 $0.018$ 至 $0.024$（$d=4$）与 $0.055$ 至 $0.091$（$d=3$），故二阶矩主体不是环-环重叠而是森林-森林重叠，由此把 (B) 的硬核收窄为 (B1) $R_{11}\le K_1$，并把主攻方向转到森林侧（Cayley 型可数对象）；同时更正 R1681 的环长「$O(\log n)$」说法为亚线性幂律 $\bar\ell=1.790\,n^{0.344}$（$d=4$）与 $1.788\,n^{0.386}$（$d=3$），给出可检验预言：$n=100$ 时 $\bar\ell\approx8.7$、森林份额 $\approx0.87$。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1682（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1682 | (A4') and appendix.startswith('| R1682 | 见正文')
open('research/r1682_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
