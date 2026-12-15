# -*- coding: utf-8 -*-
"""R2494-A driver: typed local no-go, exact controls, interval certificate, atomic docs."""
import hashlib
import itertools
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2494.certify_cached import certify as certify_typed

DOC = ROOT / "随机图去环数.md"
README = ROOT / "research" / "README.md"
BACKUP = ROOT / "logs" / "backups" / "随机图去环数_pre-r2494-20261211.md"
EXPECTED = "fa82bbb9db21cd473c73f4f2b4932019302b6ce4818c083b94ea19703a29ed96"


def cut_control():
    vals = [Fraction(0), Fraction(1,4), Fraction(1,2), Fraction(3,4), Fraction(1)]
    accepted = 0
    for d in range(1,5):
        for seq in itertools.product(vals, repeat=d):
            y = sum(seq) - max(seq)
            lhs = min(Fraction(1), max(Fraction(0), y))
            for j in range(d):
                for theta in (Fraction(0), Fraction(1)):
                    rhs = theta + (1-theta)*(sum(seq)-seq[j])
                    if lhs > rhs:
                        raise AssertionError((seq,j,theta,lhs,rhs))
                    accepted += 1
    # Corrupted cap weight must fail.
    seq = (Fraction(1,2), Fraction(1,2))
    y = sum(seq)-max(seq)
    lhs = min(Fraction(1), max(Fraction(0), y))
    bad_rhs = Fraction(-1) + 2*y
    if not lhs > bad_rhs:
        raise AssertionError("corrupted cut not rejected")
    return {"accepted":accepted,"corrupted_cap_rejected":True,
            "domain":"all sequences of length <=4 over {0,1/4,1/2,3/4,1}"}


def exact_typed_engine():
    pe = [Fraction(1,2), Fraction(1,3), Fraction(1,6)]
    loads = [Fraction(1,2), Fraction(1,4), Fraction(1)]
    rows = []
    for d in range(1,5):
        brute = Fraction(0)
        for seq in itertools.product(range(3), repeat=d):
            prob = Fraction(1)
            for j in seq: prob *= pe[j]
            a = [loads[j] for j in seq]
            brute += prob*min(Fraction(1), max(Fraction(0), sum(a)-max(a)))
        grouped = Fraction(0)
        for c0 in range(d+1):
            for c1 in range(d-c0+1):
                c2 = d-c0-c1
                cnt = (c0,c1,c2)
                prob = Fraction(math.factorial(d),1)
                for c,p in zip(cnt,pe): prob *= p**c/math.factorial(c)
                a = []
                for j,c in enumerate(cnt): a += [loads[j]]*c
                grouped += prob*min(Fraction(1), max(Fraction(0), sum(a)-max(a)))
        if brute != grouped:
            raise AssertionError((d,brute,grouped))
        rows.append({"d":d,"beta":str(brute)})
    return {"engine":"Fraction sequence enumeration versus count-vector grouping",
            "rows":rows,"all_exact":True}


def once(t, old, new):
    if t.count(old) != 1:
        raise AssertionError((old[:100], t.count(old)))
    return t.replace(old, new, 1)


def update_docs(cert, cutgate, exactgate):
    raw = DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest() != EXPECTED:
        existing = raw.decode("utf-8")
        if "[R2494-A]" not in existing:
            raise AssertionError("fingerprint")
        m = re.search(r"\[R2494-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)", existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),
                "delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),
                "sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t = raw.decode("utf-8")
    old_lines = t.count("\n"); old_bytes = len(raw)
    status = r"""[S0.0] 当前前线
object=最新 R = R2494-A。P1a 未达成；所有权 LP 的 $(d,m)$ 类型负载坐标（$d$ 为分支度、$m$ 为度 3 邻点数）在 ER $c=3$ 已有率级 no-go：$K=10$、每割 $20000$ 条样本、区间对偶加尾校正给可交付删除密度至多 $0.1300154427$，低于 $θ_{RS}(3)=0.13480$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2494-A：$(d,m)$ 类型均场、帽感知仿射割、$1890$ 变量／$6690$ 约束有限 LP 与 $1034$ 条目区间对偶；该局部坐标仍不能到达 P1a 靶值。
object=已证／已否：R2493-A 度对负载 no-go；R2492-A 自由端口放大；R2491-A 完全二部图闭式；R2490-A 正则 LP 闭式；R2489-A 零边界桥放大。
object=下一动作：① 在约化最小度 3 多重图上引入完整邻居度直方图、二跳类型或短环类型负载；② 求 $c=3$ 约化图 LP 极限；③ 推广至 $c\ge c_3$；④ E′ 局部稳定严格化。
object=禁止把 $(d,m)$ 类型均场上界当作真实图 LP 最优值；禁止把采样割的松弛值当作构造下界；禁止省略尾校正后外推。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    s=t.index("[S0.0] 当前前线\n"); e=t.index("\n[S0.1] 问题、模型与记号",s)
    t=t[:s]+status+t[e:]
    rb=r"""[R2494-A]
object=$(d,m)$ 局部类型负载均场、帽感知仿射割与 ER $c=3$ 率级坐标 no-go；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=ER $c=3$ 的度 2 级归约骨架；类型 $\tau=(d,m)$，$d\ge3$ 为分支度，$m\in\{0,\ldots,d\}$ 为度 3 邻点数；$Q_d=\operatorname{Pois}(\lambda)_d/\nu_b$、$R_d=\operatorname{Pois}(\lambda)_{d-1}/\nu_2$，$r_3=R_3$，$P_v(d,m)=Q_d\binom dm r_3^m(1-r_3)^{d-m}$、$P_e(d,m)=R_d\binom{d-1}m r_3^m(1-r_3)^{d-m-1}$。
exact=(i) 类型收益（PROOF_CANDIDATE）：对对称负载 $x_{\tau\sigma}\in[0,1]$，$B(x)=\sum_\tau P_v(\tau)\beta_\tau(x)-\frac12\sum_\tau P_v(\tau)d_\tau\sum_\sigma P_e(\sigma)x_{\tau\sigma}$，$\beta_\tau=\mathbb E\min(1,\sum_{i=1}^{d_\tau}x_{\tau\sigma_i}-\max_i x_{\tau\sigma_i})$，$\sigma_i$ 独立按 $P_e$ 抽取。
exact=(ii) 帽感知割（PROVED）：对任意序列 $a$、任选坐标 $j$ 与 $\theta\in[0,1]$，$\min(1,\sum a-\max a)\le\theta+(1-\theta)(\sum a-a_j)$；按样本平均即得 $\beta_\tau$ 的有效仿射上界，采样只影响松弛松紧，不影响合法性。
exact=(iii) 有限 LP（COMPUTATIONALLY_VERIFIED）：$K=10$ 截断后有 $60$ 类型、$1890$ 变量、$6690$ 个已求解约束；每型每轮 $20000$ 条固定种子样本，$80$ 轮割平面；尾校正保持完整 $r_3$，只归一化低度 law。
exact=(iv) 区间对偶（COMPUTATIONALLY_VERIFIED）：$1034$ 个非零有理化对偶条目、90 位区间算术、总负违例 $2.9299969\times10^{-6}$，认证 $B_K\le0.236577207205742$。
exact=(v) 尾校正（COMPUTATIONALLY_VERIFIED）：$\tau\le0.000326096944873$、$\sigma\le0.000904806565750$、$\mu\le4.069318824230676$；$B\le(1-\tau)B_K+\tau(3+\mu/2)+\sigma(\mu+1)\le0.242728600110051$。
exact=(vi) 率级 no-go（PROOF_CANDIDATE）：$\nu_b\le0.535641216647536$，故任何只依赖约化骨架端点 $(d,m)$ 类型的负载场，其 whp 可交付删除密度至多 $0.130015442678101<0.13480$；该坐标不能闭合 P1a，下一信息量必须是完整邻居度直方图、二跳类型或短环结构。
residual=类型 LLN、图相关负载表紧性与尾 TV 界已有证明骨架但尚未独立审计；采样割给出真实类型均场上界的充分放松，不声称该上界紧，也不声称真实图 $LP^*$ 值已确定。
gate=research/r2494/finalize_r2494.py；research/r2494/typed_meanfield.py；research/r2494/typed_sampled_certify.py；research/r2494/certify_cached.py；decycling_results/finiten/r2494_typed_A_k10.npz；decycling_results/finiten/r2494_typed_dual_certificate_k10.json；decycling_results/finiten/r2494_gate.json；Fraction 序列／计数向量双引擎、帽割穷举 control、对偶符号 control。
relation=把 R2493-A 的度对坐标排除提升为 $(d,m)$ 类型坐标排除；可交付上界从 $0.1278782937$ 放宽到 $0.1300154427$，符合坐标更灵活后的方向，但仍低于 P1a 靶值。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-113（R2494-A）：ER $c=3$ 级归约骨架的 $(d,m)$ 类型负载坐标不能交付 P1a；帽感知采样割、区间对偶与尾校正给可交付删除密度至多 $0.1300154427$。下一构件是完整邻居度直方图、二跳类型或短环类型的负载场，或直接证明真实约化图 LP 的密度极限。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq='exact=队首（R2493 更新）：① 建立自由端口块计数／税（GAP-111）；② 在约化最小度 3 多重图上求邻居度多重组／短环类型负载均场 LP，或直接证明 $c=3$ 约化图 LP 极限（GAP-112）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq='exact=队首（R2494 更新）：① 建立自由端口块计数／税（GAP-111）；② 在约化最小度 3 多重图上求完整邻居度直方图／二跳类型／短环类型负载均场 LP，或直接证明 $c=3$ 约化图 LP 极限（GAP-113）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2494-A 审稿（PROOF_CANDIDATE）：档次为一般图论类型均场与 ER 率级坐标 no-go；强项是帽感知割的全称有效性、$60$ 类型有限 LP、$1034$ 条目区间对偶和显式尾校正。硬伤一是类型 LLN 与图相关负载表紧性尚未独立审计；硬伤二是采样割只给充分放松，未证明上界接近真实类型最优；硬伤三是 $(d,m)$ 排除不触及真实 LP 值。升档路径为补全局部 LLN、用第二套区间引擎复核对偶，并把坐标提升到完整邻居度直方图或二跳类型后给出正面 ER 实例化；未通过前不计 P1a 完成。
"""
    t=once(t,"\n[S12] 当前状态、依赖地图与下一步\n","\n"+review+"\n[S12] 当前状态、依赖地图与下一步\n")
    dl=db=0
    for _ in range(20):
        z=t.replace("__LINES__",str(old_lines+dl)).replace("__BYTES__",str(old_bytes+db)).replace("__DL__",f"{dl:+d}").replace("__DB__",f"{db:+d}")
        ndl=z.count("\n")-old_lines; ndb=len(z.encode("utf-8"))-old_bytes
        if (ndl,ndb)==(dl,db): t=z; break
        dl,db=ndl,ndb
    else: raise AssertionError("fixed point")
    if any(x in t for x in ("__LINES__","__BYTES__","__DL__","__DB__")): raise AssertionError("placeholder")
    if "|" in t or "\r" in t or "\t" in t: raise AssertionError(("format",t.count("|"),t.count("\r"),t.count("\t")))
    for line in t.splitlines():
        if line.count("$")%2: raise AssertionError(("dollars",line[:100]))
        if len(line.encode("utf-8"))>1600 and ("R2494" in line or "GAP-113" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2494"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2494-A 脚本（2026-12-11；$(d,m)$ 类型负载 no-go）

- r2494/typed_meanfield.py — 类型分布、帽感知割与精确收益／梯度。
- r2494/typed_sampled_certify.py — $K=10$ 采样割 LP、矩阵与对偶缓存。
- r2494/certify_cached.py — 尾一致重求解、90 位区间对偶与 Poisson 尾校正。
- r2494/finalize_r2494.py — 精确双引擎、control、原子文档更新与总检。
- JSON decycling_results/finiten/r2494_typed_dual_certificate_k10.json 与 decycling_results/finiten/r2494_gate.json。
- 口径：排除 ER $c=3$ 的 $(d,m)$ 类型坐标，不声称真实图 LP 最优值或 P1a 已证。
"""
    if "### R2494-A 脚本" in r: raise AssertionError("index")
    README.write_text(r.rstrip()+"\n"+idx,encoding="utf-8",newline="\n")
    return {"lines":t.count("\n"),"bytes":len(t.encode("utf-8")),"delta_lines":dl,"delta_bytes":db,"sha256":hashlib.sha256(t.encode("utf-8")).hexdigest()}


def run(cmd):
    env=os.environ.copy(); env["PYTHONIOENCODING"]="utf-8"
    p=subprocess.run(cmd,cwd=ROOT,env=env,text=True,encoding="utf-8",errors="replace",capture_output=True,timeout=600)
    if p.returncode!=0: raise RuntimeError((cmd,p.returncode,p.stdout,p.stderr))
    return p.stdout.strip()


def main():
    t0=time.time()
    cutgate=cut_control(); exactgate=exact_typed_engine()
    cert=certify_typed(10,20000)
    if float(cert["certified_decycling_upper"])>=0.1301: raise AssertionError(cert)
    if not cert["control_positive_dual_rejected"]: raise AssertionError("control")
    doc=update_docs(cert,cutgate,exactgate)
    gr=run([sys.executable,"-B","tools/doc_guard.py","record"])
    gc=run([sys.executable,"-B","tools/doc_guard.py","check"])
    quick=run([sys.executable,"-B","tools/verify_r18.py","--quick"])
    out={"all_pass":True,"cut_control":cutgate,"exact_engine":exactgate,"certificate":cert,"document":doc,
         "doc_guard_record":gr,"doc_guard_check":gc,"quick_verify_tail":quick[-1000:],"sec":time.time()-t0}
    p=ROOT/"decycling_results"/"finiten"/"r2494_gate.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
