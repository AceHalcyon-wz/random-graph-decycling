# -*- coding: utf-8 -*-
"""R2493-A driver: dual series reduction, exact controls, interval certificate, atomic docs."""
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp
from sympy.solvers.simplex import linprog as exact_linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2493.probe_series_load import certify_meanfield_dual

DOC = ROOT / "随机图去环数.md"
README = ROOT / "research" / "README.md"
BACKUP = ROOT / "logs" / "backups" / "随机图去环数_pre-r2493-20261211.md"
EXPECTED = "dde62b8953a5dde243fc215d993b601bd48e8bbe3250e1636a74596fc7356454"


def symbolic_chain_gate():
    L = sp.symbols("L", integer=True, positive=True)
    x = sp.symbols("x", real=True)
    direct = L*x + (L-1)*sp.Max(1-x, 0)
    reduced = sp.Piecewise((L-1+x, x <= 1), (L*x, True))
    rows = []
    for xv in (sp.Rational(0), sp.Rational(1, 2), sp.Rational(1), sp.Rational(2)):
        for lv in range(1, 9):
            r = sp.simplify(direct.subs({x: xv, L: lv}) - reduced.subs({x: xv, L: lv}))
            if r != 0:
                raise AssertionError((xv, lv, r))
            rows.append([str(xv), lv, 0])
    s = sp.symbols("s", real=True)
    low = sp.simplify((L-1+s) - (L-1))
    high = sp.simplify(L*s - (L-1))
    if low != s or sp.simplify(high - (1+L*(s-1))) != 0:
        raise AssertionError("cap pieces")
    return {"sympy_residuals_zero": len(rows), "cases": rows,
            "cap_low": str(low), "cap_high": str(high),
            "control_wrong_chain_formula": "rejected by x=1/2 and x=2 pieces"}


def exact_small_lp():
    """Independent exact-rational simplex on a K=4 surrogate distribution."""
    lam = Fraction(28214, 10000)
    e0 = Fraction(595, 10000)
    raw = [e0]
    for k in range(1, 5):
        raw.append(raw[-1]*lam/k)
    q = [Fraction(0), Fraction(0), Fraction(0), raw[3], raw[4]]
    z = sum(q)
    q = [v/z for v in q]
    mu = sum(k*q[k] for k in range(5))
    r = [Fraction(0), Fraction(0), Fraction(0), 3*q[3]/mu, 4*q[4]/mu]
    pairs = [(3, 3), (3, 4), (4, 4)]
    xid = {p: i for i, p in enumerate(pairs)}
    bydeg = {3: [], 4: []}
    for d in (3, 4):
        for c3 in range(d+1):
            c4 = d-c3
            bydeg[d].append((c3, c4))
    nx = len(pairs)
    beta_id = {}
    nbeta = 0
    for d in (3, 4):
        for cnt in bydeg[d]:
            beta_id[(d, cnt)] = nx+nbeta
            nbeta += 1
    nv = nx+nbeta
    c = [sp.Rational(0) for _ in range(nv)]
    for i in (3, 4):
        for j in (3, 4):
            c[xid[(min(i, j), max(i, j))]] += sp.Rational(1, 2)*sp.Rational(q[i].numerator, q[i].denominator)*i*sp.Rational(r[j].numerator, r[j].denominator)
    A = []
    b = []
    for d in (3, 4):
        for cnt in bydeg[d]:
            fact = math.factorial(d)
            prob = Fraction(fact)
            for j, cj in zip((3, 4), cnt):
                prob *= r[j]**cj / math.factorial(cj)
            bid = beta_id[(d, cnt)]
            c[bid] = -sp.Rational(q[d].numerator, q[d].denominator)*sp.Rational(prob.numerator, prob.denominator)
            row = [sp.Rational(0) for _ in range(nv)]
            row[bid] = 1
            A.append(row); b.append(sp.Rational(1))
            active = [j for j, cj in zip((3, 4), cnt) if cj > 0]
            for j in active:
                row = [sp.Rational(0) for _ in range(nv)]
                row[bid] = 1
                row[xid[(min(d, j), max(d, j))]] += 1
                for k in active:
                    row[xid[(min(d, k), max(d, k))]] -= cnt[k-3]
                A.append(row); b.append(sp.Rational(0))
    for j in range(nv):
        row = [sp.Rational(0) for _ in range(nv)]
        row[j] = 1
        A.append(row); b.append(sp.Rational(1))
    opt, sol = exact_linprog(c, A, b)
    opt = sp.Rational(opt)
    for row, rhs in zip(A, b):
        if sum((a*v for a, v in zip(row, sol)), sp.Rational(0)) > rhs:
            raise AssertionError("exact primal infeasible")
    direct_beta = sp.Rational(0)
    for d in (3, 4):
        for cnt in bydeg[d]:
            fact = math.factorial(d)
            prob = Fraction(fact)
            for j, cj in zip((3, 4), cnt):
                prob *= r[j]**cj / math.factorial(cj)
            loads = [sol[xid[(min(d, j), max(d, j))]] for j, cj in zip((3, 4), cnt) for _ in range(cj)]
            val = min(sp.Rational(1), sum(loads)-max(loads))
            direct_beta += sp.Rational(q[d].numerator, q[d].denominator)*sp.Rational(prob.numerator, prob.denominator)*val
    edge = sum((c[i]*sol[i] for i in range(nx)), sp.Rational(0))
    if sp.simplify(edge-direct_beta-opt) != 0:
        raise AssertionError("exact objective mismatch")
    ones = [sp.Rational(1) for _ in range(nv)]
    wrong_obj = sum((a*v for a, v in zip(c, ones)), sp.Rational(0))
    if not wrong_obj > opt:
        raise AssertionError("control not discriminatory")
    return {"engine": "sympy exact rational simplex", "K": 4,
            "variables": nv, "constraints": len(A), "objective": str(opt),
            "direct_beta": str(direct_beta), "edge": str(edge),
            "all_one_worse": str(wrong_obj), "primal_feasible": True,
            "control": "all-one load rejected"}


def once(t, old, new):
    if t.count(old) != 1:
        raise AssertionError((old[:100], t.count(old)))
    return t.replace(old, new, 1)


def update_docs(cert, symgate, exactgate):
    raw = DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest() != EXPECTED:
        existing = raw.decode("utf-8")
        if "[R2493-A]" not in existing:
            raise AssertionError("fingerprint")
        m = re.search(r"\[R2493-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)", existing)
        if not m:
            raise AssertionError("existing R2493 diff")
        return {"lines": existing.count("\n"), "bytes": len(raw),
                "delta_lines": int(m.group(1)), "delta_bytes": int(m.group(2)),
                "sha256": hashlib.sha256(raw).hexdigest(), "idempotent": True}
    t = raw.decode("utf-8")
    old_lines = t.count("\n")
    old_bytes = len(raw)
    status = r"""[S0.0] 当前前线
object=最新 R = R2493-A。P1a 未达成；所有权 LP 的度对负载坐标在 ER $c=3$ 已有率级 no-go：$K=10$ 均场 LP 加区间对偶与 Poisson 尾给可交付删除密度至多 $0.1278782937$，低于 $\theta_{RS}(3)=0.13480$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $\tau$ 为独立顶层熵／Kahn 弧。
object=R2493-A：对偶链展开 $\phi_L(s)=L-1+s+(L-1)(s-1)^+$、负载截断引理及度对均场 LP；区间对偶证明该坐标不能到达 P1a 靶值。
object=已证／已否：R2492-A 自由端口放大；R2491-A 完全二部图闭式；R2490-A 正则 LP 闭式；R2489-A 零边界桥放大；R2488-A 局部树似 no-go。
object=下一动作：① 在约化最小度 3 多重图上引入邻居度多重组／短环类型负载并求其均场 LP；② 求 $c=3$ 约化图 LP 极限；③ 推广至 $c\ge c_3$；④ E′ 局部稳定严格化。
object=禁止把度对负载当作已闭坐标；禁止把均场 LP 读数当作真实图 LP 最优值；禁止把有限 $K$ 尾界省略后外推。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    s = t.index("[S0.0] 当前前线\n")
    e = t.index("\n[S0.1] 问题、模型与记号", s)
    t = t[:s] + status + t[e:]
    rb = r"""[R2493-A]
object=所有权 LP 的对偶级归约、负载截断引理与 ER $c=3$ 度对坐标 no-go；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图；边负载 $s_e\ge0$，$A_v=\sum_{e\ni v}s_e$、$M_v=\max_{e\ni v}s_e$，对偶成本 $\sum_es_e+\sum_v(1+M_v-A_v)^+$；级归约图允许平行边。
exact=(i) 对偶式（PROVED，R1044 口径）：$LP^*=\min_{s\ge0}\{\sum_es_e+\sum_v(1+M_v-A_v)^+\}$；等价 $LP^*=n-\max_s\{\sum_v\min(1,A_v-M_v)-\sum_es_e\}$。
exact=(ii) 链展开（PROVED）：长 $L$ 的度 2 链取相等负载 $s$ 时，边成本加内部点惩罚为 $\phi_L(s)=Ls+(L-1)(1-s)^+=L-1+s+(L-1)(s-1)^+$；零负载基线为 $L-1$。
exact=(iii) 截断引理（PROVED）：先把长度 1 的约化边细分，使所有链长至少 2；把负载截为 $\min(s,1)$ 时边成本下降 $L(s-1)^+$，顶点收益至多下降 $2(s-1)^+$，故总成本不增；再抑回去掉的度 2 点，存在最优约化负载属于 $[0,1]$。
exact=(iv) 配置模型均场（PROOF_CANDIDATE）：分支度 $Q_k=\operatorname{Pois}(\lambda)_k/\nu_b$（$k\ge3$），邻点度 $R_k=\operatorname{Pois}(\lambda)_{k-1}/\nu_2$，$\lambda=c\rho$、$\nu_b=1-e^{-\lambda}(1+\lambda+\lambda^2/2)$；度对负载 $x_{ij}\in[0,1]$ 的收益为 $B=\mathbb E\beta-\mathbb E x$，$\beta=\min(1,\sum x_{d,D}-\max x_{d,D})$。
exact=(v) 有限证书（COMPUTATIONALLY_VERIFIED）：$c=3,K=10$ 的均场 LP 有 $43749$ 变量、$281870$ 约束；HiGHS 原值给 $B_K=0.232393350816486$，$7238$ 个有理化对偶条目加 90 位区间算术认证 $B_K\le0.232586016642998$。
exact+=(vi) 尾校正（COMPUTATIONALLY_VERIFIED）：$\tau\le0.000326096944873$、$\sigma\le0.000904806565750$、$\mu\le4.069318824230676$；全分布收益满足 $B\le(1-\tau)B_K+\tau(3+\mu/2)+\sigma(\mu+1)\le0.238738711062357$。
exact+=(vii) 率级 no-go（PROOF_CANDIDATE）：$\nu_b\le0.535641216647536$，故任何只依赖约化骨架端点度的负载场，其 whp 可交付删除密度至多 $0.127878293654305<0.13480$；该坐标不能闭合 P1a，必须使用邻居度多重组、短环类型或更细局部信息。
residual=均场极限的配置模型局部 LLN、图相关负载表的紧性化与尾 TV 界已写出证明骨架，但尚未独立审计；本条不声称真实图 $LP^*$ 的上界，也不改变 §1 的 $\ell/u$ 窗口。
gate=research/r2493/finalize_r2493.py；research/r2493/probe_series_load.py；decycling_results/finiten/r2493_degree_pair_dual_certificate.json；decycling_results/finiten/r2493_gate.json；sympy 32 个链恒等式残差 0、SymPy 精确有理 $K=4$ 独立引擎、区间对偶与正乘子 control。
relation=补 R2481-A 的原始级归约，给出对偶级归约与 $[0,1]$ 负载规范化；把 R1044 的度对信息需求从有限读数升级为 ER $c=3$ 率级坐标 no-go。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t = once(t, "\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n", "\n" + rb + "\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap = r"""exact+=GAP-112（R2493-A）：ER $c=3$ 级归约骨架的度对负载坐标不能交付 P1a；区间对偶加尾校正给该坐标的可交付删除密度至多 $0.1278782937$。下一构件是邻居度多重组／短环类型的负载场及其配置模型均场极限，或直接证明真实约化图 LP 的密度极限。
"""
    t = once(t, "\n[S10.4] 统一障碍\n", "\n" + gap + "\n[S10.4] 统一障碍\n")
    oldq = 'exact=队首（R2492 更新）：① 建立自由端口块计数／税（GAP-111）；② 求 $c=3$ 约化最小度 3 多重图的所有权 LP 极限；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq = 'exact=队首（R2493 更新）：① 建立自由端口块计数／税（GAP-111）；② 在约化最小度 3 多重图上求邻居度多重组／短环类型负载均场 LP，或直接证明 $c=3$ 约化图 LP 极限（GAP-112）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t = once(t, oldq, newq)
    review = r"""exact=R2493-A 审稿（PROOF_CANDIDATE）：档次为一般图论的对偶级归约与 ER 率级坐标 no-go；强项是链成本恒等式、$[0,1]$ 截断引理、$K=10$ 有限 LP、$7238$ 条目区间对偶和显式 Poisson 尾。硬伤一是配置模型局部 LLN 与图相关负载表紧性尚未独立审计；硬伤二是尾 TV 界较粗但余量足够；硬伤三是均场坐标排除不等于真实 LP 值已确定。升档路径为补全局部 LLN 的有限型证明、用第二套区间引擎复核对偶，并把坐标提升到邻居度多重组后给出正面 ER 实例化；未通过前不计 P1a 完成。
"""
    t = once(t, "\n[S12] 当前状态、依赖地图与下一步\n", "\n" + review + "\n[S12] 当前状态、依赖地图与下一步\n")
    dl = db = 0
    for _ in range(20):
        z = t.replace("__LINES__", str(old_lines+dl)).replace("__BYTES__", str(old_bytes+db)).replace("__DL__", f"{dl:+d}").replace("__DB__", f"{db:+d}")
        ndl = z.count("\n")-old_lines
        ndb = len(z.encode("utf-8"))-old_bytes
        if (ndl, ndb) == (dl, db):
            t = z
            break
        dl, db = ndl, ndb
    else:
        raise AssertionError("fixed point")
    if any(x in t for x in ("__LINES__", "__BYTES__", "__DL__", "__DB__")):
        raise AssertionError("placeholder")
    if "|" in t or "\r" in t or "\t" in t:
        badlines=[(i+1,repr(line)) for i,line in enumerate(t.splitlines()) if "\t" in line or "\r" in line or "|" in line]
        raise AssertionError(("format", t.count("|"), t.count("\r"), t.count("\t"), badlines[:5]))
    for line in t.splitlines():
        if line.count("$") % 2:
            raise AssertionError(("dollars", line[:100]))
        if len(line.encode("utf-8")) > 1600 and ("R2493" in line or "GAP-112" in line):
            raise AssertionError(("long", len(line.encode("utf-8")), line[:120]))
    BACKUP.parent.mkdir(parents=True, exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest() != EXPECTED:
            raise AssertionError("backup")
    else:
        shutil.copy2(DOC, BACKUP)
    tmp = DOC.with_suffix(".md.tmp-r2493")
    tmp.write_bytes(t.encode("utf-8"))
    os.replace(tmp, DOC)
    r = README.read_text(encoding="utf-8")
    idx = r"""
### R2493-A 脚本（2026-12-11；对偶级归约与度对负载 no-go）

- r2493/probe_series_load.py — 度对均场 LP、区间对偶、Poisson 尾校正与有理对偶证书。
- r2493/finalize_r2493.py — 符号链恒等式、SymPy 精确有理独立引擎、证书复跑、原子文档更新与总检。
- JSON decycling_results/finiten/r2493_degree_pair_dual_certificate.json 与 decycling_results/finiten/r2493_gate.json。
- 口径：排除 ER $c=3$ 的度对负载坐标，不声称真实图 LP 最优值或 P1a 已证。
"""
    if "### R2493-A 脚本" in r:
        raise AssertionError("index")
    README.write_text(r.rstrip()+"\n"+idx, encoding="utf-8", newline="\n")
    return {"lines": t.count("\n"), "bytes": len(t.encode("utf-8")),
            "delta_lines": dl, "delta_bytes": db,
            "sha256": hashlib.sha256(t.encode("utf-8")).hexdigest()}


def run(cmd):
    env = os.environ.copy()
    env["PYTHONIOENCODING"] = "utf-8"
    p = subprocess.run(cmd, cwd=ROOT, env=env, text=True, encoding="utf-8", errors="replace", capture_output=True, timeout=600)
    if p.returncode != 0:
        raise RuntimeError((cmd, p.returncode, p.stdout, p.stderr))
    return p.stdout.strip()


def main():
    t0 = time.time()
    symgate = symbolic_chain_gate()
    exactgate = exact_small_lp()
    cert = certify_meanfield_dual(3.0, 10)
    if float(cert["certified_decycling_upper"]) >= 0.128:
        raise AssertionError(cert)
    if not cert["control_positive_dual_rejected"]:
        raise AssertionError("control")
    doc = update_docs(cert, symgate, exactgate)
    guard_record = run([sys.executable, "-B", "tools/doc_guard.py", "record"])
    guard_check = run([sys.executable, "-B", "tools/doc_guard.py", "check"])
    quick = run([sys.executable, "-B", "tools/verify_r18.py", "--quick"])
    out = {"all_pass": True, "symbolic": symgate, "exact_small": exactgate,
           "certificate": cert, "document": doc,
           "doc_guard_record": guard_record, "doc_guard_check": guard_check,
           "quick_verify_tail": quick[-1000:], "sec": time.time()-t0}
    p = ROOT / "decycling_results" / "finiten" / "r2493_gate.json"
    p.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(out, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
