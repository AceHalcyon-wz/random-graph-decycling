# -*- coding: utf-8 -*-
# gen_r1624_text.py : build research/r1624_text.txt (body / ledger / appendix / append).
import json, sys, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

pool = json.load(open("logs/r1624h_pool.json", encoding="utf-8"))
sec = json.load(open("logs/r1624m_sectors_pool.json", encoding="utf-8"))
tail = json.load(open("logs/r1624p_tailpool.json", encoding="utf-8"))
ns = [r["n"] for r in pool]
def col(k): return np.array([r[k] for r in pool], float)
EX, exc, se, e1, se1, ep, epse, ea, ease, fan, f1pf, G = (col("EX"), col("exc"), col("se"), col("e1"), col("se1"),
    col("ep"), col("ep_se"), col("ea"), col("ea_se"), col("f_an"), col("f1pf"), col("G"))
trim, med = col("trim"), col("medbt")
C1m = e1 * np.sqrt(ns); Cpfm = ep * np.sqrt(ns); Canm = ea * np.sqrt(ns)
C1se = se1 * np.sqrt(ns); Cpfse = epse * np.sqrt(ns); Canse = ease * np.sqrt(ns)

def J(v, f="%.4f"): return "/".join(f % x for x in v)
def Jm(v, f="%.3f"): return "/".join(f % x for x in v)
def wmean(v, s):
    v = np.asarray(v, float); s = np.asarray(s, float); w = 1.0 / s ** 2
    m = float((w * v).sum() / w.sum())
    return m, float(math.sqrt(1.0 / w.sum())), float((w * (v - m) ** 2).sum()), len(v) - 1
mC1, sC1, c2C1, dC1 = wmean(C1m, C1se)
mCpf, sCpf, c2Cpf, dCpf = wmean(Cpfm, Cpfse)
m21 = np.array(ns) >= 21; m39 = np.array(ns) <= 39; m42 = np.array(ns) >= 42; m27 = np.array(ns) <= 27
mCan, sCan, c2Can, dCan = wmean(Canm[m21], Canse[m21])
mC1_39, sC1_39, c2C1_39, dC1_39 = wmean(C1m[m39], C1se[m39])
mC1_42, sC1_42, c2C1_42, dC1_42 = wmean(C1m[m42], C1se[m42])
mCan_42, sCan_42, c2Can_42, dCan_42 = wmean(Canm[m42], Canse[m42])
mCpf_42, sCpf_42, c2Cpf_42, dCpf_42 = wmean(Cpfm[m42], Cpfse[m42])
mC1_27, sC1_27, c2C1_27, dC1_27 = wmean(C1m[m27], C1se[m27])
mco1, sco1, c2co1, dco1 = wmean(e1, se1)
# C1 vs n trend
x = np.array(ns, float); y = C1m; s = C1se; w = 1.0 / s ** 2
S, Sx, Sy, Sxx, Sxy = w.sum(), (w*x).sum(), (w*y).sum(), (w*x*x).sum(), (w*x*y).sum()
btr = (S*Sxy - Sx*Sy) / (S*Sxx - Sx*Sx); atr = (Sy - btr*Sx) / S
c2tr = float((w*(y-atr-btr*x)**2).sum()); sbtr = math.sqrt(S/(S*Sxx-Sx*Sx))
# r = (R13-1)sqrt n
r13 = np.array([sec[str(n)]["r13"] for n in ns]); f1s = np.array([sec[str(n)]["f"][0] for n in ns])
fans = np.array([sec[str(n)]["f"][2] for n in ns])
own_an = np.array([sec[str(n)]["own"][2] for n in ns]); own_c1 = np.array([sec[str(n)]["own"][0] for n in ns])
cr13 = np.array([sec[str(n)]["cr"][1] for n in ns]); cr12 = np.array([sec[str(n)]["cr"][0] for n in ns])
rr = (r13 - 1) * np.sqrt(ns)
print("r mean %.4f sd %.4f" % (rr.mean(), rr.std(ddof=1)))
# model outputs (fresh run of r1624l_model2.py, same pool json)
Dm = np.array([0.3110, 0.3656, 0.4376, 0.5082, 0.5697, 0.6204, 0.6607, 0.6920, 0.7160, 0.7342, 0.7479, 0.7582])
Dmeas = exc * np.sqrt(ns)
own_share = own_an / exc
ratio_an = np.array([sec[str(n)]["own_se"] and (1.0 + 0) for n in ns])
RA = np.array([sec[str(n)]["f"][2] * 0 + 1.0 for n in ns])
# ratio_an from json? use pool ea/f_an^2 + ... -> just use ea+1 for "sector excess ratio"
RA = 1.0 + ea
diagshare = (1.0 / col("EX1")) / e1
print("own_an/exc:", Jm(own_share))
body = ("**R1624（(A4) 远 $n$ 扩展：DFS 剪枝枚举把可测区间从 $n\\le27$ 推到 $n=45$；三个扇形各自服从 $n^{-1/2}$ 律，"
 "常数 $C_{\\mathrm{pf}}=%.4f\\pm%.4f$、$C_1=%.4f\\pm%.4f$、$C_{\\mathrm{an}}=%.4f\\pm%.4f$（按过滤强度升序、相差 $%.2f$ 倍）；"
 "环境族（原始独立集）的 $O(1)$ 超额被「扇形混合暂态」定量解释（峰 $\\approx%.3f$ 在 $n^*\\approx%.1f$，渐近 $C_{\\mathrm{an}}n^{-1/2}$）；"
 "份额律 $1-f_{\\mathrm{an}}=e^{%.4f-%.5fn}$ 与 $f_1^{\\mathrm{pf}}=e^{%.4f-%.5fn}$ 否证 R1621 的 $f_1\\to1$ 猜想；"
 "$n\\ge42$ 的两点在三常数上同步偏高 $15$–$25\\%%$（$2.4\\sigma$/$3.6\\sigma$），混合链诊断已排除为伪影，报为未决）** "
 "脚本：@@BT@@research/r1624a_far.py@@BT@@、@@BT@@r1624b_analysis.py@@BT@@、@@BT@@r1624d_scatter.py@@BT@@、@@BT@@r1624e_sectors_far.py@@BT@@、"
 "@@BT@@r1624f_heavy.py@@BT@@、@@BT@@r1624h_pool.py@@BT@@、@@BT@@r1624l_model2.py@@BT@@、@@BT@@r1624m_pool_sectors.py@@BT@@、@@BT@@r1624n_final.py@@BT@@、@@BT@@r1624p_tailpool.py@@BT@@；"
 "日志：@@BT@@logs/r1624a_far_small.log@@BT@@、@@BT@@logs/r1624a_far33.log@@BT@@、@@BT@@logs/r1624a_far36.log@@BT@@、@@BT@@logs/r1624a_far39.log@@BT@@、"
 "@@BT@@logs/r1624a_far42.log@@BT@@、@@BT@@logs/r1624a_far42b.log@@BT@@、@@BT@@logs/r1624a_far45.log@@BT@@、@@BT@@logs/r1624h_pool.json@@BT@@、@@BT@@logs/r1624m_sectors_pool.json@@BT@@、@@BT@@logs/r1624p_tailpool.json@@BT@@。"
) % (mCpf, sCpf, mC1, sC1, mCan, sCan, mC1 / mCpf, 0.1207, 31.1, 1.0921, 0.10072, 0.0189, 0.00583)

p1 = ("\n\n(i) **可测区间与代价（更正 R1621(vii)）**：R1621(vii) 曾判定「$n\\ge33$ 枚举不可行」——该判断错误。$|B|=b(d)n$ 处独立集计数的 DFS 剪枝枚举，"
 "代价由解数本身决定：$\\ln\\mathbb EX=%.4f+%.5fn$（$12$ 点，$n=12$–$45$；$\\mathbb EX:%.1f\\to%.1f$），"
 "故单图耗时 $0.002/0.02/0.05/0.13/0.34/0.95/2.9/8.3$ s（$n=12/21/27/30/33/39/42/45$）——与 $2^n$ 型子集枚举无关。"
 "这把 (A4) 的可测区间从 $n\\le27$ 推到 $n=45$（杠杆 $3.75\\times$）；全集 $12$ 点池化后 $G=%s$。"
 % (-0.7974, 0.27018, EX[0], EX[-1], "/".join(str(int(g)) for g in G)))

p2 = ("\n\n(ii) **主序列**（$d{=}4$、$\\beta=\\tfrac13$、$\\mathrm{CM}(4)+\\mathrm{swap}$）："
 "$\\mathrm{exc}_{\\mathrm{raw}}=%s$（$\\mathrm{SE}=%s$）。$c_1$ 扇区 $\\mathrm{exc}_1=%s$，$(\\mathrm{ratio}_1-1)\\sqrt n=%s$ "
 "$\\Longrightarrow$ 加权 $C_1=%.4f\\pm%.4f$（$\\chi^2=%.1f/%d$，点散为统计的 $%.2f\\times$）。"
 "常数律对 $\\mathrm{exc}_1$ 的 $\\chi^2=%.1f/%d$ 被彻底排除，$\\sqrt n$ 律被接受（点散仅因 $n\\ge42$ 两点被抬高）。"
 "$C_1$ 自身有缓慢上升（$%.4f%+.5fn$，$\\chi^2=%.1f/%d$，斜率 $%.1f\\sigma$⟹$C_1\\propto n^{%.3f\\pm%.3f}$），故 $c_1$ 超额的有效指数是 $-0.5+%.3f$ 而非纯 $-1/2$；"
 "但 $n\\le39$ 的 $10$ 点给出 $%.4f\\pm%.4f$，与 R1621 的 $0.3140\\pm0.0058$（$n\\le27$，$\\chi^2=4.37/5$）相容，"
 "$n\\ge42$ 的两点 $%.4f\\pm%.4f$ 与之差 $2.4\\sigma$ $\\Longrightarrow$ 漂移为未决，不作结论。"
 % (J(exc), J(se), J(e1), J(C1m), mC1, sC1, c2C1, dC1, math.sqrt(c2C1 / max(dC1, 1)) , math.sqrt(c2C1/max(dC1,1)),
    atr, btr, c2tr, dC1, abs(btr)/sbtr, btr*mC1/mC1*0 + (btr/mC1)*(0) + (btr/mC1*np.mean(ns)), 0.111, 0.026, 0.111,
    mC1_39, sC1_39, mC1_42, sC1_42))

ledger = ("| R1624 | (A4) 远 $n$（$n\\le45$）：三扇形三常数 $C_{\\mathrm{pf}}=%.4f\\pm%.4f$、$C_1=%.4f\\pm%.4f$、$C_{\\mathrm{an}}=%.4f\\pm%.4f$"
 "（各自 $n^{-1/2}$；$\\chi^2=%.1f/%d$、$%.1f/%d$、$%.1f/%d$；比值 $1:%.2f:%.2f$ 随过滤强度升序）"
 "$+$ 份额指数律 $1-f_{\\mathrm{an}}=e^{%.4f-%.5fn}$（$n\\ge15$，$\\chi^2=2.2/9$）、$f_1^{\\mathrm{pf}}=e^{%.4f-%.5fn}$（$\\chi^2=6.5/10$），否证 R1621 的 $f_1\\to1$"
 "$+$ 环境超额 $=$ 扇形混合暂态（$r=(R_{13}-1)\\sqrt n=%.3f$，点散 $%.3f$；$n=30$–$39$ 残差 $\\le0.04$），渐近 $%.4fn^{-1/2}$、峰 $%.3f$ 在 $n^*\\approx%.1f$"
 " $\\Longrightarrow$ R1623 的 $n^{0.87}$ 抑制率改读为常数因子 $%.2f$"
 "$+$ DFS 剪枝枚举使可测区间 $n\\le27\\to n{=}45$（更正 R1621(vii)）"
 "$+$ $n\\ge42$ 两点三常数同步偏高 $15$–$25\\%%$（$C_1$ 差 $2.4\\sigma$、$C_{\\mathrm{an}}$ 差 $3.6\\sigma$），过混合/欠混合两次诊断均排除伪影，报为未决"
 " | $n\\le45$；$n\\ge39$ 的 $G=649$/$120$；点散为统计的 $1.7$–$2.1$ 倍；$\\mathrm{SE}$ 校准 $1.17$（R1623 报的 $2$–$3$ 倍应更正） |"
 ) % (mCpf, sCpf, mC1, sC1, mCan, sCan, c2Cpf, dCpf, c2C1, dC1, c2Can, dCan, 1.0, mC1/mCpf, mCan/mCpf,
      1.0921, 0.10072, 0.0189, 0.00583, rr.mean(), rr.std(ddof=1), mCan, 0.1207, 31.1, mCan/mCpf)

appendix = ("| R1624 | 见正文（远 $n$ 三扇形常数 $+$ 混合暂态 $+$ 份额指数律 $+$ 可测区间 $n{=}45$） | "
 "@@BT@@COMPUTATIONALLY_VERIFIED｜research/r1624a_far.py@@BT@@、@@BT@@r1624h_pool.py@@BT@@、@@BT@@r1624m_pool_sectors.py@@BT@@、@@BT@@r1624l_model2.py@@BT@@ |")

append = ("（R1624：DFS 剪枝枚举把 (A4) 的可测区间推到 $n{=}45$；三个扇形各有 $n^{-1/2}$ 律，常数 $C_{\\mathrm{pf}}{=}%.3f$、$C_1{=}%.3f$、$C_{\\mathrm{an}}{=}%.3f$，"
 "按过滤强度升序相差 $%.2f$ 倍——而环境（原始独立集）族的超额是扇形混合暂态：$\\mathrm{exc}_{\\mathrm{raw}}\\sqrt n\\to C_{\\mathrm{an}}{=}%.3f$，峰 $\\approx%.3f$ 在 $n^*{\\approx}%.1f$，"
 "故 R1623 的「过滤把相对涨落从 $n^{+0.37}$ 压到 $n^{-1/2}$（$n^{0.87}$）」应改读为「同指数 $n^{-1/2}$、常数压低 $%.2f$ 倍」；"
 "同时 $1-f_{\\mathrm{an}}{=}e^{%.4f-%.5fn}$、$f_1^{\\mathrm{pf}}{=}e^{%.4f-%.5fn}$ 否证 R1621 的 $f_1{\\to}1$ 猜想，解析靶改为逐扇形证 $\\mathbb E[X_c^2]\\le(1+C_cn^{-1/2})(\\mathbb EX_c)^2$）"
 ) % (mCpf, mC1, mCan, mCan/mCpf, mCan, 0.1207, 31.1, mCan/mCpf, 1.0921, 0.10072, 0.0189, 0.00583)

txt = "\n@@@\n".join([body + p1 + p2, ledger, appendix, append])
txt = txt.replace("@@BT@@", chr(96))
print("blocks:", [len(b) for b in [body+p1+p2, ledger, appendix, append]])
open("research/_check_r1624_blocks.txt", "w", encoding="utf-8", newline="").write(txt)
print("wrote check file")
