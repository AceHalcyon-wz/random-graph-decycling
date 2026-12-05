# -*- coding: utf-8 -*-
import shutil, time
P = r'D:\Users\15272\Desktop\AI4MATH\随机图去环数.md'
body = "(i) **饱和律（结构层，可复核）**：$d{=}4$、$k=2n/3$、$n{=}18$（$206$ 集）/$21$（$330$ 集）下**每个** pf $k$-子集都满足 $e(A)=|A|=k$（边界恰 $s(A)=2k$，零例外），每个分量恰单圈（连通占比 $93.7\\%/86.4\\%$）。$P[e(A){=}k]=1.27\\times10^{-3}$（$n{=}21$，$6\\times10^4$ 随机 $k$-集）且 $P[e(A)\\le k{-}1]<1.7\\times10^{-5}$（LDP 尾部陡降）$\\Longrightarrow$ pf 只占 $e{=}k$ 的**饱和面**；$u:=P[\\mathrm{unicyc}\\mid e{=}k]=0.768/0.616/0.480/0.393$（$n{=}12/15/18/21$，单调降）。故 $p(r)=P[e_1{=}e_2{=}k]\\cdot P[u_1u_2\\mid e_1{=}e_2{=}k]$，即 $\\rho=\\rho_e\\rho_u$（精确分解）。\n(ii) **边数通道承载全部中部压制（判决，推翻 R1598 诊断）**：对 $e(A){=}k$ 类**精确枚举**（不做结构判据，$40$–$60$ 图/点）得 $\\rho_e$ 与 pf 通道 $\\rho$ 对照（$n{=}21$，$r{=}7,\\dots,14$）：$\\rho_e=6.66/1.11/\\mathbf{0.494}/\\mathbf{0.545}/1.36/6.92/64.9/941$，$\\rho=4.69/1.22/\\mathbf{0.635}/\\mathbf{0.618}/1.17/4.73/51.1/2477$ $\\Longrightarrow$ **中部 $\\rho<1$ 已在边数通道内**，$\\rho_u=\\rho/\\rho_e\\in[0.68,2.63]$ 仅为 $O(1)$ 结构调制（对角 $r{=}k$ 处 $\\rho_u=1/u$ 恒等校验通过）；ratio$_e=1.065$（$n{=}21$）$\\approx$ ratio $=1.0445$。R1598 的 $\\mathrm{corr}(e_1,e_2)\\approx0$ 是**均值附近**读数，LDP 尾部（$e{=}k$ 饱和面）联合概率比仍强负 $\\Longrightarrow$「中部抑制 $=$ 分量拓扑级、非边数矩」须限定（尾部不成立）。\n(iii) **精确闭式 $+$ 模型不可互换（硬警告）**：配对模型下 $\\rho_e$ 有精确 $4$ 参数闭式（色对计数权 $\\big[\\prod_a(4|a|)!\\big/\\cdots\\big]/(4n{-}1)!!$ 的四块 $(\\mathrm R,\\mathrm S,\\mathrm T,\\mathrm U)$ 匹配求和，约束 $e_1{=}e_2{=}k$ 加四行和）；MC（$400$ 图）三位吻合（$p_{e0}=0.021354$ vs $0.021376$；$\\rho_e(r{=}4,\\dots,8)=3.059/0.978/1.187/4.687/46.83$ vs $3.053/0.967/1.181/4.746/46.78$）。但配对模型中部 $\\rho_e\\approx0.94$–$1.05$（**无压制**）vs 简单图 $0.49$–$0.55$：双层边可同时补贴 $e_1,e_2$，**simplicity 条件化本身产生负相关** $\\Longrightarrow$ (A4) 不得以配对模型替代简单图。\n(iv) **ratio 高精度重测（$300$ 图/点，jackknife SE）**：$1.0588(12)/1.0591(15)/1.0512(18)/1.0445(21)/1.0461(24)$，$\\mathrm{SE}\\le0.006$；$n{=}27$（$12$ 图）$1.0390$、$n{=}30$（$6$ 图）$1.0387$ $\\Longrightarrow$ ratio${-}1\\approx0.045$–$0.059$、$n{=}12\\to30$ 仅降 $0.02$，**无「随 $n$ 趋 $1$」分辨信号**（R1595/R1596 的 $8$–$30$ 图读数被噪声主导；「ratio_pf$\\to1$」降级为「ratio 有界 $\\le1.06$」）。逐 $r$ 记账（$n{=}21$）：远翼 $+0.109$、$r{=}8$ $+0.039$、近对角 $r{=}11..14$ $+0.143$、中区 $r{=}9,10$ $-0.247$，净值 $+0.044$ $\\Longrightarrow$ 余量是三区近抵消。\n(v) **零模型三兄弟**：$G(n,p)$ 逐点 $\\rho(r)\\ge1$（$n{=}12/15/18$ 中部 $2.09$–$2.61$），与引理（给定 $G[R]$ 两臂独立 $\\Rightarrow\\rho=\\mathbb E[h^2]/p_0^2\\ge1$）一致；固定边数 $G(n,m)$ 中部 $\\rho>1$ 而远翼 $\\rho<1$；**匹配 $\\mathbb E[X]$** 的 $G(n,m)$ 反而更强中部压制（$n{=}15$：$r{=}6$ 时 $0.091$）但 ratio 升到 $1.70$–$2.21$（度涨落混合通道）$\\Longrightarrow$ **度正则性不是中部压制的必要条件，全图边预算条件化已足够**；结合 (iii)，简单图与配对模型的差异再定位为 simplicity 条件化。\n(vi) **(A4) 状态更新**：解析靶由「$R$-块条件接线律」收窄为「**简单图上 $e_1{=}e_2{=}k$ 的联合 LDP**（四块计数矩阵 $+$ 无双边条件 $+$ 四行和）$+$ 有界结构调制 $\\rho_u\\le2.63$」；「率重合」在配对模型上已由精确式确认（$\\rho_e^{\\rm mid}=\\Theta(1)$），简单图版本必须显式处理 double-edge 排除。"
ledger = "| R1618 | (A4) 通道定位：饱和律（pf $k$-集恒 $e{=}k$、$P[e\\le k{-}1]<1.7e{-}5$）$+$ $e$-通道精确枚举 $\\rho_e^{\\rm mid}=0.494/0.545$（pf $0.635/0.618$）$\\Longrightarrow$ 中区压制在边数通道、$\\rho=\\rho_e\\rho_u$、$\\rho_u\\in[0.68,2.63]$；配对模型精确 $4$-参数闭式（MC 三位吻合）但中部无压制（$0.94$–$1.05$）$\\Longrightarrow$ simplicity 不可替换；ratio $300$ 图重测 $1.0445$–$1.0591$、$n{=}30$ 仍 $1.0387$（无趋 $1$ 信号）；零模型三兄弟（$G(n,p)$ 全 $\\ge1$；边预算条件化已足产生中部压制） | 简单图 $\\rho_e$ 的联合 LDP 解析式未导出；$\\rho_u$ 的 $r$-依赖无闭式；$n\\ge27$ 高精度待跑完 |"
head = "**R1618（(A4) 通道定位：伪森林饱和律 $+$ 边数通道 vs 结构通道；主载体 $=$ 简单图边数通道；机制与模型选择判决）** 新读数（`research/r1618a..i*.py`，日志 `logs/r1618*.log`）。"
ts = time.strftime('%Y%m%d_%H%M%S')
bk = r'D:\Users\15272\Desktop\AI4MATH\logs\backups\随机图去环数.' + ts + '.md'
shutil.copy2(P, bk)
b = open(P, 'rb').read()
assert b[:3] == b'# \xe9' and b.count(b'\r\n') == 0
lines = b.decode('utf-8').split('\n')
n0, L0 = len(lines), len(b)
i_body = next(i for i,l in enumerate(lines) if l.startswith('**R1617（'))
i_led = next(i for i,l in enumerate(lines) if l.startswith('| R1617 |'))
assert i_body == 1112, i_body
assert i_led == 1480, i_led
lines[i_body+1:i_body+1] = ['', head + body]
lines[i_led+1:i_led+1] = [ledger]
out = '\n'.join(lines)
open(P, 'wb').write(out.encode('utf-8'))
b2 = open(P, 'rb').read()
print('backup', bk)
print('lines', n0, '->', len(out.split('\n')), 'bytes', L0, '->', len(b2))
print('R1618 hits', out.count('R1618'), 'ledger', out.count('| R1618 |'))
for i,l in enumerate(out.split('\n')):
    if l.startswith('**R1618') or l.startswith('| R1618 |'):
        print('line', i+1, 'len', len(l), l[:40])
