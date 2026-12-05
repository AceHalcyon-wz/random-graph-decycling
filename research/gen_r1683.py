# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1683_body.txt',encoding='utf-8').read()
ledger=r"""| R1683 | (A4) **环对象分解**：$X_1=\sum_cX_c$（环对象同环归并）给精确分解 $\mathrm R_{11}-1=\mathrm A+\mathrm B$，$\mathrm A$ 为同环有序对、$\mathrm B-1$ 为跨环有序对；块公式 $\mathrm A\approx(1+D/\lambda)/K$（$K$ 载体数、$\lambda$ 平均块大小、$D$ 块色散）在 $9$ 个 $d=4$ 点闭合到 $0.5\%$ 至 $2.4\%$；$\mathrm A\propto n^{-1.933}$（$0.12814\to0.01036$，$n=12\to48$），而 $K\propto n^{2.86}$、$\lambda\propto n^{0.72}$、$D\propto n^{3.79}$（$\mathrm A$ 慢于 $1/K$ 全由块内过散 $D/\lambda\propto n^{3.07}$ 承担）；**跨环项是平台**：$\mathrm B-1$ 在 $n=12/15$ 为负、$n=15.7$ 变号，$n=18$ 至 $48$ 十点（剔 $n=42$ 重尾离群）均值 $+0.0273\pm0.0029$（点散 $0.0092$，斜率 $-0.00041\pm0.00029$ 不显著）$\Longrightarrow$ $\mathrm R_{11}-1=\mathrm A+\pi$，$\pi=+0.0273\pm0.0029$；$d=3$ 镜像为跨环项从负侧趋零（$-0.090\to-0.003$）且块强过散（$D/\lambda=0.81\to19.4$，与 $d=4$ 的 $0.066\to1.93$ 反向）；短环存在性噪声 $\mathrm{Var}(\ell_3)/(\mathbb E X_1)^2$ 由占 $\mathrm R_{11}-1$ 的 $34\%$ 降到 $7.5\%$，图间长度类负相关 $r(\ell_3,\ell_5)=-0.14$ 至 $-0.59$ 指示长度类竞争；**更正 R1682 (iii)**：$C_{11}=(\mathrm R_{11}-1)\sqrt n$ 由 $0.354$（$n\le24$）降到 $0.272$（$36$）、$0.335/0.203/0.173$（$39/45/48$）$\Longrightarrow$ 非常数、连通扇区超量衰减快于 $n^{-1/2}$，但扇区混合因子 $\mathrm C_{\mathrm{net}}/C_{11}$ 稳定在 $0.64\to0.59$；据此 (B1) 为 (B) 的充分非必要条件，硬核化为 (H1) $\mathrm A$ 的块内衰减机制与 (H2) 平台 $\pi$ 的图级来源 | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1967_cycobj.py、r1969_cycobj_ext.py、r1970_cycobj_an.py、r1974_cycobj_big.py |"""
appendix=r"""| R1683 | 见正文 (i)–(viii)（环对象分解恒等式与 $\mathrm A/\mathrm B$ 的推导；块公式的三量近似与九点比值表；$d=4$ 与 $d=3$ 两张剖面全量（$\mathbb E X_1$、$K$、$\lambda$、$D$、$\mathrm A$、$\mathrm B-1$、$\mathrm R_{11}-1$）；大 $n$ 四点的 jackknife 标准误、逐图 $X_1$ 与 $n=42$ 离群判定；平台统计（均值、点散、斜率）；短环通道与跨长度相关表；扇区渐近九点表与 $C_{11}$ 完整序列；对 R1682 (iii) 的更正与混合因子稳定性的两种口径；(H1)(H2) 的表述与断言 A1–A6） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜logs/r1969_cycobj_ext.json、logs/r1974_cycobj_big.json |"""
append=r""" **R1683 推进**：把连通单圈扇区的二阶矩按**环对象**做精确分解 $X_1=\sum_cX_c$，得 $\mathrm R_{11}-1=\mathrm A+\mathrm B$（同环有序对 + 跨环有序对），并证明块内项服从三量块公式 $\mathrm A\approx(1+D/\lambda)/K$（$K$ 载体数、$\lambda$ 平均块大小、$D$ 块色散），$9$ 个 $d=4$ 点闭合到 $0.5\%$ 至 $2.4\%$；实测 $\mathrm A\propto n^{-1.933}$（$0.12814\to0.01036$，$n=12\to48$，降 $12.4$ 倍），而其慢于 $1/K$ 的全部原因是块内过散（$D/\lambda\propto n^{3.07}$）。**关键结构发现**：跨环项 $\mathrm B-1$ 不是常数衰减项而是**平台**——$n=12/15$ 为负、$n=15.7$ 变号，$n=18$ 至 $48$ 十点（剔 $n=42$ 重尾离群）均值 $+0.0273\pm0.0029$、点散 $0.0092$、斜率 $-0.00041\pm0.00029$ 不显著，故 $\mathrm R_{11}-1\to\pi=+0.027$ 有正地板。由此**更正 R1682 (iii)**：$C_{11}=(R_{11}-1)\sqrt n$ 由 $0.354$ 降到 $0.173$（$n=12\to48$），不是常数，连通扇区超量衰减快于 $n^{-1/2}$；但扇区混合因子 $0.64\to0.59$ 稳定，故 R1682 的混合因子成立、错在把 $C_{11}$ 当常数。$d=3$ 镜像是跨环项从负侧趋零（$-0.090\to-0.003$）且块强过散（$D/\lambda\to19$）。结构后果：(B1) 只是 (B) 的充分非必要条件（$\mathrm R_{11}$ 有正地板而净 $\mathrm{ratio}-1$ 靠 $f_1^2$ 下降与 $\mathrm{ex}_{12}<0$ 衰减），硬核正确化为 (H1) $\mathrm A\propto n^{-1.933}$ 的块内机制（环对象上的生成森林计数）与 (H2) 平台 $\pi$ 的图级来源（长度类竞争 $r(\ell_3,\ell_5)=-0.14$ 至 $-0.59$ + 载体数涨落）。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1683（'), body[:40]
assert ledger.startswith('| R1683 | (A4'), ledger[:30]
assert appendix.startswith('| R1683 | 见正文'), appendix[:30]
assert ledger.count('|')==4, ledger.count('|')
assert appendix.count('|')==4, appendix.count('|')
assert append.startswith('**R1683 推进**'), append[:20]
open('research/r1683_text.txt','w',encoding='utf-8').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body=%d ledger=%d appendix=%d append=%d'%(len(body),len(ledger),len(appendix),len(append)))
