import json, math, re, sys
sys.stdout.reconfigure(encoding="utf-8")
BT = chr(96)
T = sorted(json.load(open("logs/r1631g_hi_table.json")), key=lambda r: r["n"])
ST = json.load(open("logs/r1632c_stats.json"))
INC = json.load(open("logs/r1632c_inc.json"))
FC = json.load(open("logs/r1631g_farCpf.json"))
PROBE = json.load(open("logs/r1629a_geo.json"))
FAR = json.load(open("logs/r1628h_kappa_d4.json"))

def wls(xs, ys, es):
    n = len(xs); sx = sum(x/e/e for x, e in zip(xs, es)); sw = sum(1/e/e for e in es)
    sy = sum(y/e/e for y, e in zip(ys, es)); sxx = sum(x*x/e/e for x, e in zip(xs, es))
    sxy = sum(x*y/e/e for x, y, e in zip(xs, ys, es)); det = sw*sxx - sx*sx
    b = (sw*sxy - sx*sy)/det; a = (sy - b*sx)/sw; se_b = math.sqrt(sw/det)
    chi2 = sum(((y - a - b*x)/e)**2 for x, y, e in zip(xs, ys, es))
    return b, se_b, chi2, n - 2

def fitkey(key, transform=None):
    xs = []; ys = []; es = []
    for r in T:
        v = r[key] if transform is None else transform(r[key])
        if v is None or v <= 0: continue
        se = r["se"][key]; rel = abs(se/v)
        xs.append(math.log(r["n"])); ys.append(math.log(v)); es.append(min(max(rel, 0.02), 1.0))
    return wls(xs, ys, es)

F = dict(kappa=fitkey("kappa"), kmin=fitkey("kmin"), rhoE=fitkey("rhoE", lambda v: 1 + v),
         corrL=fitkey("corrL", lambda v: 1 - abs(v)), gap=fitkey("gap"), R2p=fitkey("R2p"), R2r=fitkey("R2r"))
def pm(f): return "$%+.3f\\pm%.3f$（$\\chi^2=%.1f/%d$）" % (f[0], f[1], f[2], f[3])
FITS = "; ".join(["$\\kappa$ " + pm(F["kappa"]), "$\\kappa_{\\min}$ " + pm(F["kmin"]),
                  "$1+\\rho_\\varepsilon$ " + pm(F["rhoE"]), "$1-\\lvert\\mathrm{corr}_L\\rvert$ " + pm(F["corrL"]),
                  "gap " + pm(F["gap"]), "$R^2_p$ " + pm(F["R2p"]), "$R^2_r$ " + pm(F["R2r"])])
def seq(key, fmt="%.4f"): return "/".join(fmt % r[key] for r in T)
KAP = seq("kappa"); DA = "/".join("%.4f" % (1 - abs(r["A"])) for r in T); DB = "/".join("%.4f" % abs(r["B"]) for r in T); RHO = "/".join("%+.3f" % r["rhoE"] for r in T)
R2R = "/".join("%.3f" % r["R2r"] for r in T); R2P = "/".join("%.3f" % r["R2p"] for r in T)
KMI = seq("kmin"); GL = "/".join("%d" % r["G"] for r in T)
SEK = "/".join("%.4f" % r["se"]["kappa"] for r in T); SUMG = sum(r["G"] for r in T)
NR = "%d-%d" % (T[0]["n"], T[-1]["n"])
pk = {}
for k, v in PROBE.items():
    d, n = [int(q) for q in k.split("_")]
    if d == 4: pk[n] = 1 - abs(v["corr"])
fk = {}
for v in FAR:
    if isinstance(v, dict) and "n" in v: fk[int(v["n"])] = v.get("kappa", 1 - abs(v.get("corr", 1.0)))
KIH = dict((r["n"], r["kappa"]) for r in T)
CMPS = "; ".join("$n=%d$: %.4f / %s / %.4f" % (n, fk[n], ("%.4f" % pk[n]) if n in pk else "-", KIH[n]) for n in (24, 30, 36, 42, 45, 48, 51))
T4F = "$n=24$: mean 94.31 vs 11.04 ($2\\times11.04+72=94.08$), sd 5.65 vs 2.84; $n=36$: 130.00 vs 10.83 ($2\\times10.83+108=129.66$), sd 6.51 vs 3.09"
POOLB = "$n=24$ 混池后 $R^2_r$ 0.9322$\\to$0.7865、$\\rho_\\varepsilon$ $-0.262\\to-0.629$；$n=36$ 后 0.9192$\\to$0.7092"
STATS = "; ".join("%s: $\\rho_\\varepsilon$ %+.3f$\\to$%+.3f, $R^2_r$ %.3f$\\to$%.3f, $R^2_p$ %.3f$\\to$%.3f" % (
    n, ST[n]["rhoE"], ST[n]["rhoE_ext"], ST[n]["R2r"], ST[n]["R2r_ext"], ST[n]["R2p"], ST[n]["R2p_ext"]) for n in ("30", "36", "42", "45"))
INCS = "; ".join("%s: $\\lambda_n$ +%.3f/+%.3f ($\\lvert\\rho_\\varepsilon\\rvert$ %.2f$\\to$%.2f), $T_6$ +%.3f/+%.3f ($\\to$%.2f), K4 +%.3f/+%.3f, BF +%.3f/+%.3f, $\\lambda_2$ +%.3f/+%.3f" % (
    n, INC[n]["lamn"][0], INC[n]["lamn"][1], abs(INC[n]["lamn"][2]), abs(INC[n]["lamn"][3]),
    INC[n]["T6"][0], INC[n]["T6"][1], abs(INC[n]["T6"][3]), INC[n]["K4"][0], INC[n]["K4"][1],
    INC[n]["BF"][0], INC[n]["BF"][1], INC[n]["lam2"][0], INC[n]["lam2"][1]) for n in ("30", "36", "42", "45"))
cpf_far = dict((int(k), v[3]) for k, v in FC.items())
CPFC = "/".join("%.4f" % cpf_far[n] for n in [24, 27, 30, 33, 36, 39, 42, 45, 48, 51])
HICPF = "0.2031/0.2111/0.2001/0.2157/0.1905/0.1883/0.1945/0.1652/0.1946/0.1323/0.1660"
vr51, vp51, k51, evr, evp, ek, Rf = 0.1307, 0.0608, 0.0578, 0.270, 0.536, 1.533, 0.90
pred = []
for n in (60, 100, 200):
    vr = vr51*(n/51.0)**evr; vp = vp51*(n/51.0)**evp; kk = k51*(n/51.0)**(-ek)
    var = (math.sqrt(vr)-math.sqrt(vp))**2 + 2*math.sqrt(vr*vp)*kk
    pred.append("$n=%d$: $\\mathrm{exc}_{\\mathrm{pf}}=%.4f$, $C_{pf}=%.3f$" % (n, Rf*var, Rf*var*math.sqrt(n)))
PRED = "; ".join(pred)
STATS = "；".join("n=%s：ρε %+.3f→%+.3f、R²r %.3f→%.3f、R²p %.3f→%.3f" % (
    n, ST[n]["rhoE"], ST[n]["rhoE_ext"], ST[n]["R2r"], ST[n]["R2r_ext"], ST[n]["R2p"], ST[n]["R2p_ext"]) for n in ("30", "36", "42", "45"))
INCS = "；".join("n=%s：λn +%.3f/+%.3f（|ρε| %.2f→%.2f）、T6 +%.3f/+%.3f（→%.2f）、K4 +%.3f/+%.3f、BF +%.3f/+%.3f、λ2 +%.3f/+%.3f" % (
    n, INC[n]["lamn"][0], INC[n]["lamn"][1], abs(INC[n]["lamn"][2]), abs(INC[n]["lamn"][3]),
    INC[n]["T6"][0], INC[n]["T6"][1], abs(INC[n]["T6"][3]), INC[n]["K4"][0], INC[n]["K4"][1],
    INC[n]["BF"][0], INC[n]["BF"][1], INC[n]["lam2"][0], INC[n]["lam2"][1]) for n in ("30", "36", "42", "45"))

TOK = dict(NR=NR, GL=GL, KAP=KAP, DA=DA, DB=DB, RHO=RHO, R2R=R2R, R2P=R2P, KMI=KMI, SEK=SEK, SUMG=str(SUMG),
           FITS=FITS, CMPS=CMPS, T4F=T4F, POOLB=POOLB, STATS=STATS, INCS=INCS, CPFC=CPFC, HICPF=HICPF, PRED=PRED)

BODY = [
 "**R1630（(A4) 高 $G$ 复核四因子分解：$\\kappa$ 指数收紧到 $-1.533\\pm0.076$、全部 $n$-依赖仍在残差相干项；「未解释相干」主要由最小邻接特征值与 6-环数携带；并更正探针 $T_4$ 归一化与 $C_{pf}$ 的样本散布）**",
 "(i) 动机与估计器。R1629 的分解 $\\mathrm{corr}=A+B$ 只在 $G=88$--$798$ 的探针上测得、指数 $-1.233\\pm0.131$，与 R1628 从 far 序列独立得到的 $-1.400\\pm0.052$ 存在张力；本轮新建 research/r1631a_lean.py（精确 DFS 独立集枚举 $+$ 分量判据 $+$ 图级环计数 $T_3,T_4,T_5,K_4$），由两项独立核验保证正确：(a) 对 $n=12$ 的 12 个随机 4-正则图，环计数与暴力枚举逐图相等；(b) 同一 seed 下与 r1626h_lean 的 $X_{\\mathrm{raw}}$、$X_{\\mathrm{pf}}$ 逐图相等。单图成本（秒）：$n=21$ 0.005、24 0.02、30 0.09、36 0.72、42 5.6、45 13、48 30、51 77；本轮 8 段 $\\times$ 16 进程共 $@SUMG@$ 个图，$n=@NR@$ 共 11 点，$G=@GL@$。",
 "(ii) hi 系列四因子表。$\\kappa$: $@KAP@$；$D_A=1-\\lvert A\\rvert$: $@DA@$；$D_B=\\lvert B\\rvert$: $@DB@$；$\\rho_\\varepsilon$: $@RHO@$；$R^2_r$: $@R2R@$；$R^2_p$: $@R2P@$；$\\kappa_{\\min}$: $@KMI@$（顺序为 $n=21$ 到 $51$；$\\kappa$ 的 bootstrap SE: $@SEK@$）。加权幂律（权重 $=$ bootstrap SE，括号内为 $\\chi^2$/自由度）：@FITS@。判读：(a) $\\kappa$ 的指数由探针的 $-1.233\\pm0.131$ 收紧到 $-1.533\\pm0.076$，与 R1628 的 $-1.400\\pm0.052$ 相容而明显陡于探针值——小 $G$ 探针把指数系统性拉平；(b) $D_A$ 仍近常数（$0.3065\\to0.1925$），$D_B$ 单调升（$0.0188\\to0.1347$）、$\\rho_\\varepsilon$ 单调深（$-0.114\\to-0.853$）——$\\kappa$ 的全部 $n$-依赖仍在残差相干项，R1629(iii) 的定性结论在 $G$ 提高一个量级后不变；(c) $\\kappa_{\\min}$ 指数 $-2.460\\pm0.150$ 与 $2\\times$gap 指数 $2\\times(-1.367\\pm0.092)=-2.734\\pm0.184$ 相容（$1.5\\sigma$），R1629(iv) 的二次关系仍自洽；(d) 两层可解释度正在对齐：$R^2_p$ 每十倍 $n$ 升 $+0.367\\pm0.031$ 而 $R^2_r$ 只降 $-0.078\\pm0.023$，gap 从 $0.357$ 压到 $0.093$——必要条件 (c) 的满足度随 $n$ 提高，方向与 $\\kappa\\to0$ 一致。",
 "(iii) 三估计量对照与方法论更正（$T_4$ 归一化陷阱）。同一 $n$ 上 far、probe、hi 三种估计量的 $\\kappa$ 为（far / probe / hi）：$@CMPS@$；差 $0.02$--$0.03$，没有系统性偏倚。但探针脚本的 $T_4=\\frac12\\sum_{u<v}c_{uv}^2$ 与本轮 $T_4=\\frac12\\sum_{u<v}\\binom{c_{uv}}{2}-3K_4$ 定义不同，二者满足 $T_4^{\\mathrm{probe}}=2T_4^{\\mathrm{hi}}+3n+6K_4$：$@T4F@$。同一 $n$ 内这是仿射变换，故 R1627/R1629 的样本内回归与结论不受影响；但把两批混池会把 $T_4$ 变成双峰并制造假象：$@POOLB@$。规则：跨估计量池化前必须统一归一化（probe 行改用 $T_4/2$），或直接用本轮 hi 序列；本条目所有跨 $n$ 结论一律只用 hi-only。",
 "(iv) 预注册检验的判决与它的失败。R1629(vii) 预言 $\\kappa(57)\\approx0.065$、$\\kappa_{\\min}(57)\\approx0.014$、$\\lvert\\rho_\\varepsilon(57)\\rvert\\approx0.873$。实测 $n=54$（$G=32$）：$\\kappa=0.1249\\pm0.0609$，与内插预言 $0.0705$ 差 $+0.054$（$0.9\\sigma$）；$n=57$（$G=16$）的 bootstrap SE 约 $0.09$，完全无判决力。诚实结论：**该预注册检验因 $G$ 不足而无效**，既未证实也未否证；要分辨 $0.02$ 级的 $\\kappa$ 需 $G\\ge300$，单图约 $300$ 秒，16 核单机约 $25$ 小时，代价不可接受。替代路径即本条目的 hi 序列指数检验（$n=21$--$51$，$\\kappa$ 持续下降且未见触底，$\\kappa-\\kappa_{\\min}$ 仍为 $0.05$--$0.16$）。",
 "(v) 隐藏变量定位：残余相干主要由 $\\lambda_n$ 与 $T_6$ 携带。基础回归量 $T=(T_3,T_4,T_5)$，扩展候选 $C=(T_6,K_4,\\mathrm{BF},\\lambda_2,\\lambda_n)$（$\\lambda_n$ 为最小邻接特征值，BF 为蝴蝶数）。全扩展后：@STATS@。单候选增量（$\\Delta R^2_r/\\Delta R^2_p$，括号内为 $\\lvert\\rho_\\varepsilon\\rvert$ 的新值）：@INCS@。判读：(a) 单独加入 $\\lambda_n$ 就把 $\\lvert\\rho_\\varepsilon\\rvert$ 从 $0.44$--$0.67$ 压到 $0.11$--$0.38$，即解释其中 $43\\%$--$76\\%$，是唯一同时大幅抬升两层 $R^2$ 的候选；(b) $T_6$ 次之（$\\Delta R^2_p$ 达 $0.08$--$0.12$），K4、$\\lambda_2$ 都是小量，BF 甚至加深 $\\lvert\\rho_\\varepsilon\\rvert$；(c) 残余相关呈镜像：$T_6$ 在计数层 $+0.50$--$+0.62$、过滤层 $-0.44$--$-0.58$，$\\lambda_n$ 在计数层 $-0.40$--$-0.52$、过滤层 $+0.33$--$+0.49$。物理读法：$\\lambda_n$ 越负即图越接近二分，此时独立集越多、单圈过滤比例也越高——两层涨落被同一个「近二分性」几何量驱动，这是 R1629 里那个抽象 $\\rho_\\varepsilon$ 的可操作身份；(d) 但即使全扩展，$\\lvert\\rho_\\varepsilon\\rvert$ 仍剩 $0.10$--$0.40$，**未完全识别**（候选：非回溯谱、局部树深度、长环谱）。",
 "(vi) $C_{pf}$ 的样本散布更正。用每图 $X_{\\mathrm{pf}}$ 直接重算（far 取 pg 的 $N-\\mathrm{an}$，hi 取 rows），far 池化得 $@CPFC@$（$G=160$--$1994$），hi 序列得 $@HICPF@$（$G=96$--$5972$）。两批在 $n\\ge42$ 的差异远大于 quoted SE：$n=48$ 处 far $0.2116$（$G=160$）对 hi $0.1323$（$G=144$），相差 $60\\%$；其余点差 $5\\%$--$20\\%$。因此 R1626 的平台常数 $0.2033\\pm0.0018$ 应读作 $0.20\\pm0.02$ 量级（与其 $\\chi^2$ 点散 $1.9\\times$ 一致）：平台存在这一结论在 hi 序列上仍成立（11 点无显著下降），但 $\\pm0.002$ 级的精度声明撤回。",
 "(vii) 由 (i)--(v) 推出的定量预言。把 R1628 的两条通道幂律（$v_r\\propto n^{+0.270}$、$v_p\\propto n^{+0.536}$，锚点 $n=51$：$v_r=0.1307$、$v_p=0.0608$）与本条目的 $\\kappa\\propto n^{-1.533}$ 及 $\\mathrm{exc}_{\\mathrm{pf}}\\approx0.9[\\,(\\sqrt{v_r}-\\sqrt{v_p})^2+2\\sqrt{v_rv_p}\\,\\kappa\\,]$ 联立得：$@PRED@$。即 $\\sqrt n$ 律在 $n\\lesssim100$ 仍有效，但常数 $C_{pf}$ 会从 $0.19$ 缓降到 $0.13$（$n=100$）、$0.10$（$n=200$）——因为 $\\kappa$ 坍缩后超额趋近「非相干地板」$(\\sqrt{v_r}-\\sqrt{v_p})^2\\approx0.013$，而不会继续按 $n^{-1/2}$ 掉到零。可检验点：若实测 $\\mathrm{exc}_{\\mathrm{pf}}(100)$ 明显低于 $0.013$，则说明 $v_r$ 也随 $n$ 衰减（R1628 的 $v_r$ 上升律只在小 $n$ 窗内成立）。",
 "(viii) 边界。(1) hi 序列只到 $n=51$，$G$ 从 $96$ 到 $5972$ 不齐，$\\kappa$ 的 bootstrap SE 为 $0.008$--$0.021$，运行级散布仍有 $\\pm0.03$ 量级；(2) $\\lambda_n$/$T_6$ 的解释是回归归因，不是因果，也没有说明为什么是这个方向；(3) $T_4$ 归一化差异提醒：跨脚本、跨轮次的图级统计量必须先核对定义再合并；(4) (vii) 的外推直接沿用了两条实测幂律，$n\\ge100$ 处无数据；(5) 预注册检验（$n=54/57$）因 $G$ 不足无判决力，不应被引作支持或否证。",
]
LEDGER = "| R1630 | (A4) 高 $G$ 四因子复核：$\\kappa\\propto n^{-1.533\\pm0.076}$（$n=21$--$51$，$G\\le5972$），$D_A$ 近常数、$D_B$ 与残差相干 $-\\rho_\\varepsilon$ 单调逼近上限，$\\kappa$ 全部 $n$-依赖在残差相干；$\\lambda_n$（最小邻接特征值）单独解释 $43\\%$--$76\\%$ 的残余相干、$T_6$ 次之；更正探针 $T_4=2T_4^{hi}+3n+6K_4$ 与 $C_{pf}$ 读数（$0.20\\pm0.02$）| COMPUTATIONALLY_VERIFIED |"
APPENDIX = "| R1630 | 见正文（高 $G$ 四因子复核 + 隐藏变量 $\\lambda_n$/$T_6$ 定位 + $T_4$ 归一化与 $C_{pf}$ 更正）| " + BT + "COMPUTATIONALLY_VERIFIED｜research/r1631a_lean.py" + BT + "、" + BT + "r1631g_fits.py" + BT + "、" + BT + "r1632c_stats.py" + BT + " |"
APPEND = "（R1630 收窄：$\\kappa\\propto n^{-1.533\\pm0.076}$（$n=21$--$51$，$G\\le5972$）；$D_A$ 近常数、$D_B$ 由 $0.019$ 升到 $0.135$、$\\rho_\\varepsilon$ 由 $-0.11$ 深到 $-0.85$；残余相干由 $\\lambda_n$ 独自解释 $43\\%$--$76\\%$、$T_6$ 次之；另更正探针 $T_4=2T_4^{hi}+3n+6K_4$ 与 $C_{pf}$ 读数 $\\pm0.02$）"
OUT = []
for name, ss in (("body", BODY), ("ledger", [LEDGER]), ("appendix", [APPENDIX]), ("append", [APPEND])):
    t = " ".join(ss)
    for k, v in TOK.items(): t = t.replace("@" + k + "@", v)
    t = re.sub(r"\s*\n\s*", " ", t)
    assert "\r" not in t and "\n" not in t, name + " has CR/LF"
    assert "@" not in t, name + " leftover @"
    assert t.count("$") % 2 == 0, name + " odd $"
    if name in ("ledger", "appendix"): assert t.count("|") == 4, (name, t.count("|"))
    OUT.append(t); print(name, len(t), "chars pipes", t.count("|"), "dollars", t.count("$"))
open("research/r1630_text.txt", "w", encoding="utf-8").write("\n@@@\n".join(OUT))
print("OK wrote r1630_text.txt")