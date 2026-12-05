# -*- coding: utf-8 -*-
# r1625_tokens2.py : single source of truth for all R1625 text tokens.
import json, glob, math, re, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

main = json.load(open("logs/r1625z_main.json", encoding="utf-8"))
for r in main:
    r["D"] = r["exc"] * math.sqrt(r["n"])
by = {r["n"]: r for r in main}
T = {}

# ---------- rows ----------
for n, r in by.items():
    T["ROW%d" % n] = ("$n{=}%d$（$G{=}%d$）：$\\mathbb EX{=}%.1f$、$\\mathrm{exc}{=}%+.5f\\pm%.5f$、"
                      "$C_1{=}%.4f$、$C_{\\mathrm{pf}}{=}%.4f$、$C_{\\mathrm{an}}{=}%.4f$、"
                      "$f_{\\mathrm{an}}{=}%.4f$、own$_{\\mathrm{an}}{=}%+.5f$"
                      % (n, r["G"], r["EX"], r["exc"], r["se"], r["C1"], r["Cpf"], r["Can"], r["f_an"], r["own_an"]))

# ---------- constants with subsets ----------
def const(key, sek, lo=None, hi=None):
    out = {}
    for lab, idx in (("all", [i for i, r in enumerate(main)]),
                     ("lo", [i for i, r in enumerate(main) if r["n"] <= 39]),
                     ("hi", [i for i, r in enumerate(main) if r["n"] >= 42])):
        v = np.array([main[i][key] for i in idx])
        s = np.array([main[i][sek] * math.sqrt(main[i]["n"]) for i in idx])
        w = 1 / s ** 2
        m = float((w * v).sum() / w.sum())
        se = float(1 / math.sqrt(w.sum()))
        chi = float((w * (v - m) ** 2).sum())
        dof = len(v) - 1
        out[lab] = (m, se, chi, dof, math.sqrt(chi / dof) if dof else float("nan"), len(v))
    return out
C1 = const("C1", "se1"); CPF = const("Cpf", "sepf")
CAN = const("Can", "sean")
# Can platform is a n>=21 statement
i21 = [i for i, r in enumerate(main) if r["n"] >= 21]
ilo = [i for i, r in enumerate(main) if 21 <= r["n"] <= 39]
v = np.array([main[i]["Can"] for i in i21]); s = np.array([main[i]["sean"] * math.sqrt(main[i]["n"]) for i in i21])
w = 1 / s ** 2; m = float((w * v).sum() / w.sum())
T["CAN"] = "%.4f" % m; T["CANSE"] = "%.4f" % float(1 / math.sqrt(w.sum()))
T["CANCHI"] = "%.1f/%d" % (float((w * (v - m) ** 2).sum()), len(v) - 1)
T["CANSCAT"] = "%.2f" % math.sqrt(float((w * (v - m) ** 2).sum()) / (len(v) - 1))
vl = np.array([main[i]["Can"] for i in ilo]); sl = np.array([main[i]["sean"] * math.sqrt(main[i]["n"]) for i in ilo])
wl = 1 / sl ** 2; ml = float((wl * vl).sum() / wl.sum())
T["CANLO"] = "%.4f" % ml; T["CANLOSE"] = "%.4f" % float(1 / math.sqrt(wl.sum()))
T["CANLOCHI"] = "%.1f/%d" % (float((wl * (vl - ml) ** 2).sum()), len(vl) - 1)
T["NLO"] = str(len(vl))
for lab, d in (("C1", C1), ("CPF", CPF)):
    T[lab] = "%.4f" % d["all"][0]; T[lab + "SE"] = "%.4f" % d["all"][1]
    T[lab + "CHI"] = "%.1f/%d" % (d["all"][2], d["all"][3]); T[lab + "SCAT"] = "%.2f" % d["all"][4]
    T[lab + "LO"] = "%.4f" % d["lo"][0]; T[lab + "LOSE"] = "%.4f" % d["lo"][1]
    T[lab + "HI"] = "%.4f" % d["hi"][0]; T[lab + "HISE"] = "%.4f" % d["hi"][1]
    T[lab + "HICHI"] = "%.1f/%d" % (d["hi"][2], d["hi"][3])
CANhi = [main[i]["Can"] for i in [j for j, r in enumerate(main) if r["n"] >= 42]]
wch = 1 / np.array([main[i]["sean"] * math.sqrt(main[i]["n"]) for i in i21 if main[i]["n"] >= 42]) ** 2
T["CANHI"] = "%.4f" % float((wch * CANhi).sum() / wch.sum())
T["CANHISE"] = "%.4f" % float(1 / math.sqrt(wch.sum()))
T["CANHIN"] = str(len(CANhi))
T["CANHISIG"] = "%.1f" % ((float((wch * CANhi).sum() / wch.sum()) - ml) / math.sqrt(float(1 / wch.sum()) + float(T["CANLOSE"]) ** 2))

# ---------- run-level scatter tau ----------
runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    if re.search(r"(mix|pilot)", path): continue
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r["d"] != 4 or "pg" not in r: continue
        sn = math.sqrt(r["n"])
        N = np.array(r["pg"]["N"], float); cnt = np.array(r["pg"]["cnt"], float)
        sec = np.array([(cnt[:, j] ** 2).mean() / cnt[:, j].mean() ** 2 - 1.0 for j in range(3)])
        runs.append((r["n"], path, r["G"], r["excess"], sec[0] * sn, sec[1] * sn, sec[2] * sn))
groups = {}
for n, path, G, exc, c1, cpf, can in runs: groups.setdefault(n, []).append((G, exc, c1, cpf, can))
def tau(vals):
    tot = 0.0; dof = 0
    for n, g in groups.items():
        if len(g) < 2: continue
        a = np.array([x[1] for x in g]); tot += float(((a - a.mean()) ** 2).sum()); dof += len(a) - 1
    return math.sqrt(tot / dof) if dof else float("nan")
T["TAUEXC"] = "%.4f" % tau(None)
tau_e = tau(None)
taus = []
for k, idx in (("exc", 1), ("C1", 2), ("Cpf", 3), ("Can", 4)):
    tot = 0.0; dof = 0
    for n, g in groups.items():
        if len(g) < 2: continue
        a = np.array([x[idx] for x in g])
        tot += float(((a - a.mean()) ** 2).sum()); dof += len(a) - 1
    taus.append("%s %.4f" % (k, math.sqrt(tot / dof) if dof else float("nan")))
T["TAUROWS"] = "、".join(taus)
T["NPAIRS"] = str(sum(1 for g in groups.values() if len(g) > 1))

# ---------- per-run detail for n>=42 ----------
def runrow(n):
    g = sorted(groups.get(n, []), key=lambda x: -x[0])
    return "；".join("G=%d exc=%+.5f Can=%.3f" % (x[0], x[1], x[4]) for x in g)
for n in (42, 45, 48):
    T["RUN%d" % n] = runrow(n)
    T["NRUN%d" % n] = str(len(groups.get(n, [])))

# ---------- trim diagnostics ----------
tr = []
for n in (12, 24, 39, 42, 45):
    p = "logs/r1625h_n%d.json" % n
    try: d = json.load(open(p, encoding="utf-8"))
    except Exception: continue
    sn = math.sqrt(n)
    def cv(k, key): return (d[k][key] - 1.0) * sn
    tr.append("$n{=}%d$：$C_{\\mathrm{an}}$ %.3f$\\to$%.3f、$C_1$ %.3f$\\to$%.3f"
              % (n, cv("full", "an"), cv("tr5", "an"), cv("full", "c1"), cv("tr5", "c1")))
T["TRIMROWS"] = "；".join(tr)

# ---------- D anatomy from the models log ----------
lines = open("logs/r1625y_models.log", encoding="utf-8").read().split("\n")
drows = []
KEEP = (12, 21, 30, 36, 39, 42, 45, 48)
for l in lines:
    m = re.match(r"^\s*(\d+)\s+([-+]?[\d.]+)\s+([-+]?[\d.]+)\s+([-+]?[\d.]+)\s+([-+]?[\d.]+)\s+([-+]?[\d.]+)\s+([-+]?[\d.]+)\s*$", l)
    if m:
        n = int(m.group(1))
        if n in KEEP:
            drows.append("$n{=}%d$：$D{=}%.4f$、own$_{\\mathrm{an}}\\sqrt n{=}%.4f$、cross13$\\sqrt n{=}%.4f$、$C_1f_1^2{=}%.4f$、余项$%+.4f$"
                         % (n, float(m.group(2)), float(m.group(3)), float(m.group(4)), float(m.group(5)), float(m.group(7))))
T["DROWS"] = "；".join(drows)
for l in lines:
    m = re.match(r"^n=(\d+)\s+D_meas=([\d.]+)\s+D_predA=([\d.]+)\s+diff=([-+][\d.]+)\s+\(([-+][\d.]+)%\)", l)
    if m:
        T["DIFA" + m.group(1)] = m.group(4); T["DIFPCT" + m.group(1)] = m.group(5) + "%"

# ---------- probability bound ----------
mx = max(main, key=lambda r: r["exc"])
up = mx["exc"] + mx["se"]
T["PBOUND"] = "1/(1+%.4f)=%.3f（$n$=%d，$\\mathrm{exc}$ 最大的已测点）" % (mx["exc"], 1 / (1 + mx["exc"]), mx["n"])
T["PBOUND1S"] = "1/(1+%.4f)=%.3f" % (up, 1 / (1 + up))
T["EXCMAX"] = "%.4f" % mx["exc"]
T["EXCMAXUP"] = "%.4f" % up
T["PMIN"] = "%.3f" % min(1 / (1 + r["exc"]) for r in main)

# ---------- growth / size ----------
T["EXPS"] = "%.1f" % max(r["EX"] for r in main)
T["EXLO"] = "%.1f" % min(r["EX"] for r in main)
T["T48"] = "27.4 s/图（$G$=40，$\\mathbb E X\\approx2.0\\times10^5$）"
T["NOISERMS"] = "n=27: 0.013（20 图）、30: 0.014（981）、33: 0.018（1978）、36: 0.025（1197）、39: 0.033（600）、42: 0.048（400）、45: 0.068（160）、48: 0.090（40）"
T["MATCASE"] = ("$n$=45 的 c1 扇形超额用 mat 得 0.05618（$C_1$=0.3769），用每图精确计数得 0.04540（$C_1$=0.3046），"
                "同一批数据差 24%；$n$=42 为 0.05869 对 0.05685")
T["SWAPCTRL"] = ("$n$=21：swaps=50 记 exc=$+0.09550\\pm0.00721$（对照 800 的 $+0.10674$）；"
                 "$n$=42：swaps=4000 记 $+0.13781$（对照 800 的 $+0.14188$）")
T["RESTBOUND"] = "$n\\ge39$ 时 $|$余项$|<5\\times10^{-4}$"
json.dump(T, open("logs/r1625_tokens2.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("TOKENS", len(T))
for k in ("C1", "C1SE", "C1CHI", "C1SCAT", "C1LO", "C1HI", "C1HISE", "CPF", "CPFSE", "CPFCHI", "CPFSCAT", "CPFLO", "CPFHI", "CPFLOSE", "CAN", "CANSE", "CANCHI", "CANSCAT", "CANLO", "CANLOSE", "CANLOCHI", "CANHI", "CANHISE", "CANHISIG", "TAUROWS", "PBOUND", "PBOUND1S", "PMIN", "EXPS", "EXCMAX", "EXCMAXUP", "RESTBOUND", "NPAIRS"):
    print(" ", k, "=", T.get(k))
print(" ROW45 =", T.get("ROW45"))
print(" RUN42 =", T.get("RUN42"))
print(" TRIMROWS =", T.get("TRIMROWS")[:200])
print(" DROWS =", T.get("DROWS")[:200])
