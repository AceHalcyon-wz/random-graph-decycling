# -*- coding: utf-8 -*-
import re, sys
sys.stdout.reconfigure(encoding='utf-8')
body = r'''**R1661（过滤族的重叠去耦：精确端点恒等式 $C(m)=1/U_n$、$V(t)/U_n^2$ 的全谱测量、以及 $C_n=m_n^2\rho_n$ 的双效应分解）**
(i) 动机与判据：R1652 恒等式 (2) 把 CM 侧过滤族的二阶矩比率写成 $\mathrm{ratio}^{\mathrm{CM}}_{\mathrm{pf}}=\mathrm{ratio}^{\mathrm{raw}}_{\mathrm{CM}}\cdot C_n$，其中 $C_n=\bar V_n/U_n^2$；R1659 已证 $\mathrm{ratio}^{\mathrm{raw}}_{\mathrm{CM}}\to K_d$（$K_3=3/\sqrt7$、$K_4=2$）。故「过滤族在 CM 侧也收敛到同一常数」当且仅当 $C_n\to1$。$C_n$ 是对重叠的加权平均 $C_n=\sum_t\pi(t)C(t)$，$\pi(t)\propto N_tQ(t)$，$C(t)=V(t)/U_n^2$，$V(t)=\mathbb P(\text{两副本的 }A\text{-图全单圈}\mid\lvert B\cap B'\rvert=t)$。本轮把 $C(t)$ 作为可测对象整体打开。
(ii) 结构（耦合通道唯一，可复用的描述）：在两副本条件测度下（给定 $B,B'$ 均独立），四块为块0（$R=n-2m+t$）、块1与块3（各 $m-t$）、块2（$t$）。副本 1 的 $A$-图 $=$ 块0$\cup$块3，边型只有 $(0,0)$（块0 剩余 stub 自配对）与 $(0,3)$（块3 stub 注入块0）；副本 2 的 $A$-图 $=$ 块0$\cup$块1，边型 $(0,0)$ 与 $(0,1)$。块1与块3之间的 $j$ 对边不属于任一 $A$-图，块2 的 stub 被注入消耗。于是**两个 pf 事件只通过块0 的 $(0,0)$ 边耦合**，这是 $C(t)\not\equiv1$ 的唯一来源，也是下一轮解析的唯一通道。
(iii) 精确端点恒等式：$t=m$ 时 $B'=B$，故 $A'=A$、两 pf 事件完全相同，于是 $V(m)=U_n$、$C(m)=1/U_n$ 精确成立（指数级发散）。数值检验 $n=30$：测得 $C(10)=12.4788\pm0.0849$，而 $1/U_{30}=12.5318$，差 $0.6\sigma$；这既验证采样器在谱端点正确，也说明谱上 $C(t)$ 的动态范围跨越 $0.35$ 到 $12.5$。
(iv) 全谱测量（$d=4$，$n=30$，每个 $t$ 用 $2.5\times10^5$ 个条件样本，共 $2.75\times10^6$）：$\pi(t)=0.0692,0.1263,0.1538,0.1598,0.1520,0.1331,0.1035,0.0657,0.0293,0.0069,0.0005$（$t=0..10$），$C(t)=0.490,0.853,1.136,1.245,1.197,1.017,0.867,0.796,0.905,1.735,12.479$。$\pi$ 的支撑宽（$\sigma_t\approx2.2$，$\tau$ 从 0 到 1/3 都有质量），故 $C_n$ 是宽谱上的 $\Theta(1)$ 函数之加权平均：加权预测 $\bar V_n=0.006492$ 与直接测量 $0.006699\pm0.000168$ 在 $1.2\sigma$ 内一致；这也解释了「各点 $C(t)$ 变动 25 倍而 $C_n$ 只在 $1\pm0.06$ 内波动」。
(v) 结论 A（指数去耦）：$C(t)$ 在 $\pi$ 的支撑上恒为 $\Theta(1)$ 且随 $n$ 不发散——$n=36$ 剖面 $C(2..7)=0.984,1.138,1.228,1.268,1.040,0.810$；$n=45$ 剖面 $C(3..8)=1.071,1.482,1.185,1.271,1.071,0.736$；$n=42$ 剖面 $C(0,2,3,5)=0.351,0.893,1.090,1.281$（峰始终落在 $\tau\approx b^2$ 附近）。逐点核对 $(\ln V(t))/n$ 与 $2\ln U_n/n$：$n=42,t=5$ 给 $-0.1752$ 对 $-0.1811$；$n=45,t=4$ 给 $-0.1746$ 对 $-0.1833$，差 $O(1/n)$ 而非常数。综合 $C_n$ 序列 $1.0617(12),1.0791(15),1.0429(18),1.0751(21),1.0400(24),1.0241(27),1.0511(30),0.9880(36),0.9884(42)$ 得 $\lvert\ln C_n\rvert/n\le0.005$ 且随 $n$ 下降，即 $C_n=e^{o(n)}$：**过滤族在 CM 侧不产生指数超额也不产生指数亏损**，其速率与未过滤族同为 $\gamma_d$（在 $d\le d_c$ 时 $\gamma_d=0$）。
(vi) 结论 B（常数分解，为何 $C_n\approx1$）：定义单副本边际比 $m_n=\mathbb P(\mathrm{pf}\mid B\ \text{独立且}B'\ \text{独立})/U_n$ 与两事件条件相关因子 $\rho_n=\bar V_n/\big(\mathbb P(\mathrm{pf}_A)\mathbb P(\mathrm{pf}_{A'})\big)$，则 $C_n=m_n^2\rho_n$ 精确。测量：$m_n=0.966,0.956,0.951,0.951,0.935,0.935,0.912,0.915,0.917$（$n=12,15,18,21,24,27,30,36,42$），$\rho_n=1.138,1.181,1.154,1.189,1.189,1.172,1.263,1.180,1.176$（$\approx1.18\pm0.04$）。**过滤把单副本 pf 概率压低约 $8\%$，同时把两 pf 事件的条件相关抬高约 $18\%$，两者相乘几乎相消** $\Rightarrow C_n\approx1$；这是 R1626「两通道相消」结构的又一个实例，也说明 $C_n\approx1$ 并非平凡事实而是两种系统性偏差的净结果。
(vii) 结论 C（过滤对重叠分布的影响）：$\pi$ 的均值在 $t/n$ 上从 $0.1258(12)$ 降到 $0.1173(42)$（趋向 R1656 的大 $n$ 值 $0.1131$），而 pf 接受样本的均值从 $0.1394$ 降到 $0.1192$；位移 $\Delta\tau_{\mathrm{pf}}=+0.0136(12),+0.0093(15),+0.0098(18),+0.0064(21),+0.0084(24),+0.0070(27),+0.0071(30),+0.0028(36),+0.0019(42)$ 随 $n$ 单调收缩 $\Rightarrow$ 过滤只给鞍点位置 $O(1/\sqrt n)$ 量级的偏移，不改变极限鞍点 $\tau^*=b^2$。
(viii) 直接测量与边界：$\mathrm{ratio}^{\mathrm{CM}}_{\mathrm{pf}}=1.7787(12),1.8385(15),1.8010(18),1.8775(21),1.8333(24),1.8200(27),1.8810(30),1.7886(36),1.8058(42)$，散布 $\pm0.03$ 无趋势，与 $\mathrm{ratio}^{\mathrm{raw}}_{\mathrm{CM}}$ 同步上升（$1.6753\to1.8270$），二者之差正是 $C_n$。要把 $C_\infty$ 定到 $1\%$ 需 $n\ge60$，届时 $U_n^2\approx1.1\times10^{-5}$、需 $1.2\times10^8$ 样本（不可行），故 $C_\infty$ 是否**恰为 1** 留作开放项；但「$C_n=e^{o(n)}$」与「$C_n=m_n^2\rho_n$ 的双效应」是可靠的新事实。
(ix) 下一步：(1) 解析：块0 的 $(0,0)$ 边是唯一耦合通道 $\Rightarrow$ 四块联合单圈 EGF 可用「边颜色」多重图 EGF 处理（块0 stub 分成 (0,0) 对与接收三类注入），目标给出 $\kappa(\tau)$ 与 $C_\infty$；(2) 把同一 $m^2\rho$ 分解搬到简单图侧的 $\pi\bar S/J^2$（R1652 恒等式 (3)），那里才与 $\sqrt n$ 律常数 $C=0.2107\pm0.0084$ 直接相连。'''
ledger = r'''| R1661 | (A4) 过滤族重叠去耦：精确端点 $C(m)=1/U_n$（$n=30$ 实测 $12.4788$ 对 $12.5318$）；$C_n=\bar V_n/U_n^2$ 全序列 $1.0617(12)\to0.9884(42)$ 满足 $\lvert\ln C_n\rvert/n\le0.005$（$C_n=e^{o(n)}$）；分解 $C_n=m_n^2\rho_n$，$m_n\to0.91$（边际压低 $8\%$）、$\rho_n\approx1.18\pm0.04$（相关抬高 $18\%$）相消得 $C_n\approx1$ | `COMPUTATIONALLY_VERIFIED` ｜ research/r1820_decouple.py、r1821_profile.py、r1821b_n42.py、r1822b_fullprofile.py |'''
appendix = r'''| R1661 | 见正文（$V(t)/U_n^2$ 全谱、端点恒等式、$m_n^2\rho_n$ 分解、$\mathrm{ratio}^{\mathrm{CM}}_{\mathrm{pf}}$ 序列） | `COMPUTATIONALLY_VERIFIED` ｜ research/r1820_decouple.py |'''
append = r'''（R1661 把过滤族的二阶矩比率打开为重叠谱：$\mathrm{ratio}^{\mathrm{CM}}_{\mathrm{pf}}=\mathrm{ratio}^{\mathrm{raw}}_{\mathrm{CM}}\cdot C_n$，$C_n=\sum_t\pi(t)V(t)/U_n^2$。精确端点 $t=m$ 给 $C(m)=1/U_n$（$n=30$ 实测 $12.4788\pm0.0849$ 对 $12.5318$）；$n=30$ 全谱 $C(t)=0.490,0.853,1.136,1.245,1.197,1.017,0.867,0.796,0.905,1.735,12.479$，加权与直接测量一致到 $1.2\sigma$。$C_n$ 序列 $1.0617(12)\to0.9884(42)$ 给 $\lvert\ln C_n\rvert/n\le0.005$，即 $C_n=e^{o(n)}$（过滤在 CM 侧无指数超额）；且 $C_n=m_n^2\rho_n$：边际压低 $8\%$ 与相关抬高 $18\%$ 相消，故 $C_n\approx1$ 是两个系统性偏差的净结果。两个 pf 事件只经块0 的 $(0,0)$ 边耦合，这是解析的单一通道。）'''
def flat(s): return re.sub(r'\s*\n\s*',' ',s).strip()
names=['body','ledger','appendix','append']
blocks=[flat(x) for x in [body,ledger,appendix,append]]
for nm,x in zip(names,blocks):
    assert '\n' not in x and '\r' not in x, nm
    assert '@' not in x, nm
    assert x.count('$')%2==0, (nm,x.count('$'))
    print(nm,'len',len(x),'dollars',x.count('$'),'pipes',x.count('|'))
assert blocks[0].startswith('**R1661（')
assert blocks[0].count('|')==0
assert blocks[1].count('|')==4 and blocks[2].count('|')==4,(blocks[1].count('|'),blocks[2].count('|'))
open('research/r1661_text.txt','w',encoding='utf-8',newline='').write('\n@@@\n'.join(blocks))
print('WROTE research/r1661_text.txt')
