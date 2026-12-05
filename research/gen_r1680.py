# -*- coding: utf-8 -*-
import re,sys
sys.stdout.reconfigure(encoding='utf-8')
body=open('research/r1680_body.txt',encoding='utf-8').read()
ledger=r"""| R1680 | (A4) **过滤惩罚的两条世界线**：定义 $\beta(n)=\frac1n\ln(\mathbb E X_{\mathrm{raw}}/\mathbb E X_{\mathrm{pf}})$，退火侧因 $\mathbb E X^{\mathrm{CM}}_{\mathrm{raw}}=\binom nkp_n$ 解析（R1648）故 $\beta_{\mathrm{ann}}$ 可直接测（不需简单图采样），简单侧用同种子配对重放直测 $\beta_{\mathrm{sim}}$；实测 $d=4$（$n=12$–$24$）：$\beta_{\mathrm{sim}}=0.0188/0.0311/0.0406/0.0480/0.0548$、$\beta_{\mathrm{ann}}=0.0593/0.0639/0.0689/0.0809/0.0960$，$d=3$（$n=16$–$24$）：$0.0287/0.0368/0.0430$ 与 $0.0484/0.0540/0.0582$；差 $\beta_{\mathrm{ann}}-\beta_{\mathrm{sim}}$ 为常数 $0.0351(d=4)/0.0174(d=3)$ $\Rightarrow$ 简单性只平移惩罚、PF 惩罚本身是"每分量一个环"的结构熵；配对直测给简单化因子 $R_n=1.1748\pm0.0018(d=4)/1.2661(d=3)$（复现 R1648 的 $1.1875\pm0.0136$/$1.2630$）；零自由参数公式 $\beta_{\mathrm{sim}}=h_{\mathrm{ann}}(n)+\ln R_n/n-h_{\mathrm{pf}}(n)$ 复现 $n\le24$ 内点（$\le0.0002$）并命中 $n=30,36$（预测 $0.0629,0.0694$，实测 $0.0630\pm0.0008,0.0706\pm0.0016$）与 $d=3$ 外推点 $n=32$（$0.0517$ 对 $0.0514\pm0.0004$）$\Rightarrow$ $\beta$ 的 $n$-依赖全由 raw 侧 $h_{\mathrm{ann}}\to0.287682$ 的慢收敛承担，$1/n$ 外推（$0.0891$）低估 $24\%$；$\beta_\infty(d)=0.0959/0.1169/0.1226$ 跨 $d$ 只变 $28\%$ 而 $h$ 变 $7.3$ 倍，解 $h(d)=\beta(d)$ 得 pf 族悬崖 $d^*_{\mathrm{pf}}=4.729$（低于 raw 的 $5.228$） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜research/r1955_beta_cm.py、r1956b_raw_simple.py、r1958_beta_final.py、r1959_pred_beta.py、r1960_beta_test.py |"""
appendix=r"""| R1680 | 见正文 (i)–(vii)（两侧 $\beta$ 的定义与三条测量路线；全表：$n,d,k,G$、种子、耗时、bootstrap 误差；$d=4$/$d=3$ 两侧 $\beta$ 与 $n=30,32,36$ 检验点；$R_n$ 标定与 R1648 对照；$h_{\mathrm{ann}}(n)$ 解析值表与零自由参数预测/实测对照；$1/n$ 外推偏差与慢收敛诊断；$\beta_\infty(d)$ 表、$d^*_{\mathrm{pf}}$ 自洽解与 raw $d^*$ 对照；CM 侧重尾与 $G$ 规模限制、枚举器 scan_pf 当年丢弃 $X_{\mathrm{raw}}$ 的历史坑） | %BT%COMPUTATIONALLY_VERIFIED%BT%｜logs/r1958_beta_final.json、logs/r1960_beta_test.json、logs/r1956b.log |"""
append=r""" **R1680 推进**：过滤惩罚 $\beta=h-h_{\mathrm{pf}}$ 的两条世界线都完成一阶矩直接测量——退火侧用 R1648 的解析 $\mathbb E X^{\mathrm{CM}}_{\mathrm{raw}}=\binom nkp_n$ 除以 R1675 的 CM 枚举 $\mathbb E X^{\mathrm{CM}}_{\mathrm{pf}}$ 得 $\beta_{\mathrm{ann}}=0.059$–$0.096$（$d=4$，$n=12$–$24$），简单侧用同种子配对重放直测得 $\beta_{\mathrm{sim}}=0.019$–$0.055$，差值恒为常数 $0.0351(d=4)/0.0174(d=3)$ $\Rightarrow$ PF 惩罚是"每分量一个环"的结构熵、不是简单性伪影（与 R1675 的重叠谱结论互补）；副产品 $R_n=1.1748\pm0.0018$ 配对复现 R1648；零自由参数公式 $\beta_{\mathrm{sim}}=h_{\mathrm{ann}}(n)+\ln R_n/n-h_{\mathrm{pf}}(n)$ 在内点复现 $\le0.0002$、在 $n=30,36$（$d=4$）与 $n=32$（$d=3$ 外推）全部命中 $\Rightarrow$ $\beta$ 的 $n$-依赖全归 raw 侧慢收敛，$1/n$ 外推低估渐近值 $24\%$；$\beta_\infty=0.0959/0.1169/0.1226$ 的 $d$-弱依赖给出 pf 族悬崖 $d^*_{\mathrm{pf}}=4.729$，比 raw 族的 $5.228$ 更早，(A) 的 $c>0$ 条件因此在 $d=4$ 有余量 $0.171$、$d=5$ 欠 $0.063$。"""
def flat(s):
    s=re.sub(r'\s*\n\s*',' ',s); s=re.sub(r'  +',' ',s); return s.strip()
body=flat(body); ledger=flat(ledger).replace('%BT%',chr(96)); appendix=flat(appendix).replace('%BT%',chr(96)); append=flat(append).replace('%BT%',chr(96))
for name,s in (('body',body),('ledger',ledger),('appendix',appendix),('append',append)):
    assert '\n' not in s and '\r' not in s, name
    assert '@' not in s, name
    assert s.count('$')%2==0, (name,s.count('$'))
assert body.startswith('**R1680（')
assert ledger.count('|')==4 and appendix.count('|')==4, (ledger.count('|'),appendix.count('|'))
assert ledger.startswith('| R1680 | (A4') and appendix.startswith('| R1680 | 见正文')
open('research/r1680_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join([body,ledger,appendix,append]))
print('OK body',len(body),'ledger',len(ledger),'appendix',len(appendix),'append',len(append))
