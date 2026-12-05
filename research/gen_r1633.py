import json, math, sys, re
sys.stdout.reconfigure(encoding="utf-8")
T = json.load(open("logs/r1636j_tokens.json"))
S = T["S"]; ns = T["ns"]; fp = T["fp"]
def j(seq, fmt="%.4f"): return "/".join(fmt % v for v in seq)
fw = lambda v: "%.2f" % v

body = (
"**R1633（(A4) 相干亏损的精确结构：$\\kappa=D_A-\\sigma\\lvert B\\rvert$（$\\sigma=\\mathrm{sign}(AB)$，五套协变量集 $\\times$ 11 个 $n$ 共 55 点残差 $\\le 7.2\\times10^{-15}$），并推出 $D_A=P+Q$ 的精确二分解（$P$ 为可解释度不足、$Q$ 为载荷不平行）；$P$ 指数衰减（半衰期 16）而 $Q$ 在窗口内近常数（$\\propto n^{-0.143\\pm0.141}$，半衰期 179），两量在 $n\\approx 50$ 交叉；据此撤回 R1632(v) 的 $\\kappa$ 地板构造并把地板改挂为 $Q_\\infty-\\lvert B\\rvert_\\infty\\in[0,0.041]$；$d=3$ 的 $\\kappa\\approx Q$ 且 $Q$ 随 $n$ 上升，两维分野定位于 $Q$ 的 $n$-趋势）** "
"(i) 精确恒等式与符号开关。取 $x=\\log X_{\\mathrm{raw}}$、$z=\\log p$，样本内分解 $\\mathrm{corr}=A+B$（R1629），则 $\\kappa=1-\\lvert\\mathrm{corr}\\rvert$。本数据全部点满足 $\\lvert A\\rvert\\ge 0.70>\\lvert B\\rvert$（最大 $\\lvert B\\rvert=0.198$），故 $\\kappa=1-\\lvert A+B\\rvert=D_A-\\sigma\\lvert B\\rvert$ 为精确恒等式，其中 $D_A:=1-\\lvert A\\rvert$、$\\sigma:=\\mathrm{sign}(AB)$；在五套协变量集（$T$、$T+l$、$T+6$、$T+6l$、$ALL$）与 11 个 $n$ 的全部 55 点上残差 $\\le 7.2\\times10^{-15}$。读法：$\\sigma=+1$（$A,B$ 同号）时残差相干把 $\\kappa$ 压低，$\\sigma=-1$ 时抬高。$d=4$ 的 $T+6l$ 集上 $\\sigma$ 的实际取值为 $-1$（$n=21,24$，$\\lvert B\\rvert=0.0113,0.0090$）、$+1$（$n=30$--$36$ 与 $n\\ge 42$）；$n=27,39$ 处 $\\lvert B\\rvert\\le 0.0006$，$\\sigma$ 无意义。直接推论：**R1632(v) 把 $\\kappa$ 的地板放在 $\\lvert B\\rvert$ 上不成立**——在同号区 $\\kappa=D_A-\\lvert B\\rvert<D_A$，$\\lvert B\\rvert$ 增大只会把 $\\kappa$ 压得更低；地板只能来自 $D_A$。 "
"(ii) $D_A$ 的精确二分解。由 $\\lvert A\\rvert=\\sqrt{R^2_rR^2_p}\\cdot\\lvert\\mathrm{corr}_L\\rvert$ 得 $D_A=P+Q$，其中 $P:=1-\\sqrt{R^2_rR^2_p}$（计数层与过滤层各自「没被统计量解释完」的部分）与 $Q:=\\sqrt{R^2_rR^2_p}\\,(1-\\lvert\\mathrm{corr}_L\\rvert)$（两个载荷向量的「不平行」部分）。序列（$n=21\\to 51$）：$P=$" + j(S["P"]) + "；$Q=$" + j(S["Q"]) + "；$P/Q=$" + j(S["ratio"], "%.2f") + "。$\\Longrightarrow$ $P/Q$ 从 3.93 单调降到 1.04，**几何亏损在 $n\\approx 50$ 处从「解释不足型」翻转为「载荷不平行型」**（$P=Q$ 的交叉点）。拟合：$P\\propto n^{%+.3f\\pm%.3f}$（即 $e^{%+.4f\\pm%.4f\\,n}$，半衰期 %.0f）、$Q\\propto n^{%+.3f\\pm%.3f}$（即 $e^{%+.4f\\pm%.4f\\,n}$，半衰期 %.0f）$\\Longrightarrow$ $P$ 快速消失、$Q$ 在数据窗口内与常数不可分。 "
"(iii) 修正后的地板公式。在同号区 $\\kappa=P+Q-\\lvert B\\rvert$，故 $\\kappa$ 的地板为 $Q_\\infty-\\lvert B\\rvert_\\infty$。取 $n\\ge 42$ 的均值 $Q=%.4f$、$\\lvert B\\rvert=%.4f$：若 $Q$ 恒定，则地板 $\\approx %.3f$；若 $Q$ 按幂 $-0.14$ 缓降，$n=200$ 处 $Q\\approx %.4f$、地板 $\\approx %.3f$；若按 R1630 高 $G$ 系列的 $1-\\lvert\\mathrm{corr}_L\\rvert\\propto n^{-0.388\\pm0.150}$（更陡），则 $n=200$ 处地板 $\\approx %.3f$、$\\kappa$ 的零交叉约在 $n\\approx 1.5\\times10^3$。$\\Longrightarrow$ R1632 报的 $0.0135$ 是「$\\lvert B\\rvert$ 的数值」而不是地板；地板量级应改写为 $[0,0.041]$，机制改写为 $Q$。 "
"(iv) 与既有下界的接口。R1629 给出 $\\kappa\\ge\\kappa_{\\min}=1-\\cos(\\varphi_r-\\varphi_p)$；本轮恒等式给出上侧 $\\kappa\\le D_A+\\lvert B\\rvert$（异号）或 $\\kappa\\le D_A$（同号），故有双边夹逼 $\\kappa_{\\min}\\le\\kappa\\le D_A+\\lvert B\\rvert$，两侧都可从同一批样本内算出。窗口内 $\\lvert B\\rvert\\approx 0$ 时 $\\kappa=D_A$ 精确成立（$n=27$：$0.2082$ 对 $0.2082$；$n=36$：$0.1247$ 对 $0.1251$）$\\Longrightarrow$ R1631 的「相干识别窗口」在本框架下就是 $\\lvert B\\rvert\\to 0$、$\\kappa$ 退化为纯几何量 $D_A$ 的区间；窗口外的「回弹」就是 $\\lvert B\\rvert$ 重新长回 $0.011$--$0.014$。 "
"(v) $d=3$ 对照。$d=3$ 的 $Q$ 大且上升（$n=16$--$36$：$0.3471/0.4598/0.4552/0.4773/0.5107/0.5745$）、$P$ 小（$0.0919\\to0.0471$）、$\\lvert B\\rvert\\le 0.0048$ $\\Longrightarrow$ $\\kappa\\approx Q$，且 $\\kappa$ 的上升（$0.4342\\to0.6203$）几乎全部由 $Q$ 的上升解释（$R^2_r\\approx 0.998$，$P$ 已很小）。$\\Longrightarrow$ $d=3/d=4$ 的定性分野可干净地写成「$Q$ 的 $n$-趋势相反」：$d=4$ 缓降（$-0.0039$ 每单位 $n$）、$d=3$ 上升（约 $+1.3\\times10^{-2}$ 每点）；而 $P$ 在两维都是小量/快速衰减。 "
"(vi) 预注册 $n=54$（$G=320$ 的 series 正在跑，本轮写完后落地检验）。外推：$D_A(54)=0.0910$、$P(54)=0.042$、$Q(54)=0.0453$、$\\lvert B\\rvert=0.0123$ $\\Longrightarrow$ $\\kappa(54)=0.075\\pm 0.01$。三条判别：(a) 恒等式 $\\kappa=D_A-\\sigma\\lvert B\\rvert$ 必须精确到 $10^{-13}$（任何偏离都意味着数值实现错误）；(b) $P$ 应继续按 $e^{-0.043n}$ 下降（若实测 $P(54)>0.048$ 则 $P$ 的指数律失效）；(c) $Q$ 是否跌破 $0.040$（若跌破，「$Q$ 平台」假设受挑战，地板向零靠拢）。$n=60$ 的对应预测为 $D_A=0.081$、$\\kappa=0.066$。 "
"(vii) 边界。(a) $Q$ 的幂指数误差 $\\pm0.14$，在 $n\\le 51$ 内与常数不可分，地板只能给区间；(b) $\\lvert B\\rvert$ 的平坦拟合斜率 $-0.0011\\pm0.0178$，同样只支持「窗口内平坦」；(c) 外推只有 3--10 倍窗口，且 $Q$ 的幂指数在 $d=4$ 与 $d=3$ 之间差一个量级（不可直接互推）；(d) $\\sigma$ 在 $\\lvert B\\rvert\\approx 0$ 处无定义，$n=27$/$39$ 的符号不应解读；(e) $Q$ 的物理身份未识别——它是「载荷几何的真实不平行」还是「统计量集合仍不完备」的度量，需要更高阶图统计量才能分离（$\\lambda_n$、$T_6$ 已进入 $T+6l$ 集，仍留下 $Q$ 的慢衰减）。 "
"(viii) 意义与解析靶。本轮把 R1628--R1632 的「相干亏损」拆成三个可分别证明的量：下界 $\\kappa_{\\min}$（R1629，几何地板）、$P$（可解释度不足，由 $R^2_r,R^2_p$ 度量）、$Q$（载荷不平行）；并且证明 $\\kappa$ 的渐近只由 $Q-\\lvert B\\rvert$ 决定。解析靶因此更新为两条：(a) 证 $P=o(1)$（已有数值支撑：$1-R^2_p\\propto n^{-1.65}$）；(b) 证 $Q$ 的渐近下界或指数——它决定 $\\kappa$ 地板，从而决定 $\\mathrm{exc}_{\\mathrm{pf}}$ 的下限与 $\\mathbb{P}[X_{\\mathrm{pf}}>0]$ 的最终下界。若 (b) 给出 $Q_\\infty>\\lvert B\\rvert_\\infty$，则 $n^{-1/2}$ 律在 $n\\gtrsim 10^2$ 处将被 $\\kappa$ 地板截断，$\\mathrm{exc}_{\\mathrm{pf}}$ 停在 $\\approx 2\\sqrt{v_rv_p}(Q_\\infty-\\lvert B\\rvert_\\infty)$ 的正值上。"
) % (fp["P"]["pow"][0], fp["P"]["pow"][1], fp["P"]["exp"][0], fp["P"]["exp"][1], math.log(2)/abs(fp["P"]["exp"][0]),
     fp["Q"]["pow"][0], fp["Q"]["pow"][1], fp["Q"]["exp"][0], fp["Q"]["exp"][1], math.log(2)/abs(fp["Q"]["exp"][0]),
     T["Qlate"], T["Blate"], T["Qlate"]-T["Blate"],
     0.0458*(200/51)**(-0.143), 0.0458*(200/51)**(-0.143)-T["Blate"],
     0.0458*(200/51)**(-0.388)-T["Blate"])

ledger = ("| R1633 | (A4) 精确恒等式 $\\kappa=D_A-\\sigma\\lvert B\\rvert$（$\\sigma=\\mathrm{sign}(AB)$，五套协变量集 $\\times$ 11 个 $n$ 共 55 点残差 $\\le 7.2\\times10^{-15}$）推出 $D_A=P+Q$ 二分解（$P=1-\\sqrt{R^2_rR^2_p}$、$Q=\\sqrt{R^2_rR^2_p}(1-\\lvert\\mathrm{corr}_L\\rvert)$）；$P$ 指数衰减（半衰期 16）而 $Q$ 近常数（幂 $-0.143\\pm0.141$），交叉在 $n\\approx 50$；R1632(v) 的 $\\kappa$ 地板改挂为 $Q_\\infty-\\lvert B\\rvert_\\infty\\in[0,0.041]$；$d=3$ 的 $\\kappa\\approx Q$ 且上升 | " + chr(96)+"COMPUTATIONALLY_VERIFIED"+chr(96) + "；research/r1636g_identity.py、r1636i_PQ.py |")

appendix = ("| R1633 | 见正文（$\\kappa=D_A-\\sigma\\lvert B\\rvert$ 恒等式 + $D_A=P+Q$ 二分 + 地板改挂） | "
            + chr(96)+"COMPUTATIONALLY_VERIFIED｜research/r1636g_identity.py"+chr(96) + "、"
            + chr(96)+"r1636i_PQ.py"+chr(96) + " |")

append = ("（R1633 改写：由 $\\kappa=D_A-\\sigma\\lvert B\\rvert$（55 点残差 $\\le7.2\\times10^{-15}$）与 $D_A=P+Q$，R1632(v) 把 $\\kappa$ 地板挂在 $\\lvert B\\rvert$ 上不成立（同号区 $\\lvert B\\rvert$ 只压低 $\\kappa$）；地板应为 $Q_\\infty-\\lvert B\\rvert_\\infty\\in[0,0.041]$，"
          "其中 $P$ 指数衰减（半衰期 16）、$Q$ 在 $n\\le 51$ 内近常数（幂 $-0.143\\pm0.141$）。$d=3$ 的 $\\kappa\\approx Q$ 且随 $n$ 上升，分野定位于 $Q$ 的 $n$-趋势相反）")

blocks=[body,ledger,appendix,append]
for i,b in enumerate(blocks):
    assert "\n" not in b and "\r" not in b, i
    d=b.count("$")
    assert d%2==0, (i,d)
assert ledger.count("|")==4, ledger.count("|")
assert appendix.count("|")==4, appendix.count("|")
txt="\n@@@\n".join(blocks)
open("research/r1633_text.txt","w",encoding="utf-8").write(txt)
print("lens",[len(b) for b in blocks],"total",len(txt))
print("ledger pipes",ledger.count("|"),"appendix pipes",appendix.count("|"))
print("\nBODY PREVIEW:\n", body[:600], "...\n", body[-400:])
