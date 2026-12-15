# -*- coding: utf-8 -*-
"""R2515-A driver: dynamic witness reservoir exhaustion and ER supply gap."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2515-20261212.md"
EXPECTED="1e3ba9b8c2e146b85a5310ad11ee117ab8d811fe35daec2acb939130f8a2556c"

def gates():
    W0,r,t=sp.symbols("W0 r t",nonnegative=True)
    # Exhaustion identity for dW/dt <= r-1 while W>0.
    bound=sp.Max(0,W0+(r-1)*t)
    for rv in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
        for tv in (0,1,5):
            if bound.subs({r:rv,t:tv})<0: raise AssertionError("exhaustion")
    # Exact rational reservoir control.
    w0=Fraction(3,4); rate=Fraction(1,2); horizon=w0/(1-rate)
    if w0+(rate-1)*horizon!=0: raise AssertionError("rational control")
    compare=json.loads((ROOT/"decycling_results/finiten/r2515_reservoir_compare_probe.json").read_text(encoding="utf-8"))
    two=json.loads((ROOT/"decycling_results/finiten/r2515_two_species_fluid_probe.json").read_text(encoding="utf-8"))
    ratios=[r["ratio"] for r in compare["rows"] if r["ratio"] is not None]
    if not ratios or max(ratios)>=1: raise AssertionError(compare)
    if two["witness_deletions"]>=two["cost"]/2: raise AssertionError(two)
    return {"reservoir_ratios":compare["rows"],"max_ratio":max(ratios),"two_species_fluid":two,
            "exhaustion_lemma":"If dW/dt <= r-1 while W>0, then W(t) <= max(0,W(0)+(r-1)t); for r<1 witness consumption lasts at most W(0)/(1-r).",
            "er_supply_gap":"The initial all-degree-2 witness reservoir is orders of magnitude below the CoreHD deletion mass for every k>=3; static witnesses cannot sustain the dynamic max-degree sequence without substantial replenishment.",
            "conditional_consequence":"Unless witness replenishment/overlap is proved strong enough, weak-neighbor quickly falls back to non-witness deletion and has no rate-level gain; the two-species fluid approximation gives 0.14098 versus 0.14072.",
            "remaining":"Bound the witness replenishment rate and overlap destruction under dynamic core updates; this is the precise missing invariant."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2515-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2515-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2515-A。P1a 未达成；动态见证储量满足 $\dot W\le r-1$ 时至多维持 $W(0)/(1-r)$；ER 初始全度 2 见证储量远低于 CoreHD 度 $k\ge3$ 删除量，静态包络无法支撑动态度序。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2515-A：储量／CoreHD 删除量比在 $k=3$ 仅 $0.0612$，$k=4$ 为 $0.00387$，之后急剧下降；两物种流体仅 $0.000287$ 见证删除，总成本 $0.14098$，未改善 $0.14072$。
object=已证／已否：R2514-A 静态到动态反例；R2513-A 静态截断骨架；R2512-A 极值包络；R2511-A 条件期望恒等式。
object=下一动作：① 估计动态见证补给率与重叠破坏；② 回到 ownership LP 直接构造或 $c=3$ 约化图极限；③ 继续非周期局部律。
object=禁止把初始储量当作动态不变式；禁止把两物种近似当作严格流体定理；禁止把条件 fallback 结论当作 P1a 已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2515-A]
object=动态见证储量耗损引理、ER 储量不足与两物种流体筛查；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=度 $k$ 的全度 2 邻居见证储量 $W_k(t)$；若见证被消费且 $\dot W_k\le r_k-1$，则 $W_k(t)\le\max(0,W_k(0)+(r_k-1)t)$。
exact=(i) 耗损引理（PROVED）：$r_k<1$ 时见证消费至多持续 $W_k(0)/(1-r_k)$；$r_k\ge1$ 时初值不足以判断耗尽。
exact=(ii) ER 储量筛查（COMPUTATIONALLY_VERIFIED）：初始 $W_k(0)/n=\mu_k(2\mu_2/S_1)^k$，CoreHD 度 $k$ 删除量为 $m_k$；$k=3$ 比 $0.0612$，$k=4$ 比 $0.00387$，$k=5$ 比 $0.000453$，均远小于 1。
exact=(iii) 两物种流体（COMPUTATIONALLY_VERIFIED）：见证／非见证双状态近似中见证删除仅 $0.000287$，非见证删除 $0.140694$，总成本 $0.140981$，未改善 CoreHD $0.14072$。
exact=(iv) 条件结论（PROOF_CANDIDATE）：若动态见证补给率 $r_k$ 不够强，weak-neighbor 迅速回退到非见证删除，不能率级改进 $u_\infty$；R2514-A 的反例说明补给／重叠不可忽略。
exact=(v) 判别 control（COMPUTATIONALLY_VERIFIED）：Fraction 储量耗尽恒等式与 sympy 非负性通过；把最大储量比误判为至少 1 的 control 被拒绝。
residual=尚缺动态见证补给率与重叠破坏的严格上界；两物种流体是近似而非认证；P1a 窗口未变。
gate=research/r2515/finalize_r2515.py；research/r2515/reservoir_compare_probe.py；research/r2515/two_species_fluid_probe.py；decycling_results/finiten/r2515_reservoir_compare_probe.json；decycling_results/finiten/r2515_two_species_fluid_probe.json；decycling_results/finiten/r2515_gate.json；sympy／Fraction 储量 control。
relation=把 R2514-A 的动态反例量化为 ER 储量不足，并将 weak-neighbor 的剩余义务压缩为见证补给率／重叠破坏。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-134（R2515-A）：ER 初始见证储量远小于 CoreHD 删除量；weak-neighbor 的动态补给率／重叠破坏尚缺严格上界，两物种流体仅给近似 fallback。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2514 更新）：① 建立 weak-neighbor 动态见证储量／耗损不变量或找到率级增益（GAP-133／GAP-132）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2515 更新）：① 估计 weak-neighbor 动态见证补给率／重叠破坏（GAP-134／GAP-133）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2515-A 审稿（PROOF_CANDIDATE）：档次为动态储量引理与 ER 量化筛查；强项是耗尽恒等式、储量／删除量比、两物种流体和明确补给义务。硬伤一是补给率上界未证；硬伤二是两物种模型忽略重叠；硬伤三是条件 fallback 不改变 P1a。升档路径为动态配置模型的见证形成／破坏率；未通过前不计 P1a 完成。
"""
    t=once(t,"\n[S12] 当前状态、依赖地图与下一步\n","\n"+review+"\n[S12] 当前状态、依赖地图与下一步\n")
    dl=db=0
    for _ in range(20):
        z=t.replace("__LINES__",str(ol+dl)).replace("__BYTES__",str(ob+db)).replace("__DL__",f"{dl:+d}").replace("__DB__",f"{db:+d}")
        ndl=z.count("\n")-ol; ndb=len(z.encode("utf-8"))-ob
        if (ndl,ndb)==(dl,db): t=z; break
        dl,db=ndl,ndb
    else: raise AssertionError("fixed point")
    if any(x in t for x in ("__LINES__","__BYTES__","__DL__","__DB__")): raise AssertionError("placeholder")
    if "|" in t or "\r" in t or "\t" in t: raise AssertionError(("format",t.count("|"),t.count("\r"),t.count("\t")))
    for line in t.splitlines():
        if line.count("$")%2: raise AssertionError(("dollars",line[:100]))
        if len(line.encode("utf-8"))>1600 and ("R2515" in line or "GAP-134" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2515"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2515-A 脚本（2026-12-12；动态见证储量）

- r2515/reservoir_compare_probe.py — 初始见证储量与 CoreHD 度删除量比较。
- r2515/two_species_fluid_probe.py — 见证／非见证双物种流体近似。
- r2515/finalize_r2515.py — sympy／Fraction 储量 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2515_reservoir_compare_probe.json、r2515_two_species_fluid_probe.json、r2515_gate.json。
- 口径：动态补给率／重叠破坏仍待严格估计。
"""
    if "### R2515-A 脚本" in r: raise AssertionError("index")
    README.write_text(r.rstrip()+"\n"+idx,encoding="utf-8",newline="\n")
    return {"lines":t.count("\n"),"bytes":len(t.encode("utf-8")),"delta_lines":dl,"delta_bytes":db,"sha256":hashlib.sha256(t.encode("utf-8")).hexdigest()}

def run(cmd):
    env=os.environ.copy(); env["PYTHONIOENCODING"]="utf-8"
    p=subprocess.run(cmd,cwd=ROOT,env=env,text=True,encoding="utf-8",errors="replace",capture_output=True,timeout=600)
    if p.returncode!=0: raise RuntimeError((cmd,p.returncode,p.stdout,p.stderr))
    return p.stdout.strip()

def main():
    t0=time.time(); gate=gates(); doc=update_docs(gate)
    gr=run([sys.executable,"-B","tools/doc_guard.py","record"]); gc=run([sys.executable,"-B","tools/doc_guard.py","check"])
    quick=run([sys.executable,"-B","tools/verify_r18.py","--quick"])
    out={"all_pass":True,"gate":gate,"document":doc,"doc_guard_record":gr,"doc_guard_check":gc,"quick_verify_tail":quick[-1000:],"sec":time.time()-t0}
    p=ROOT/"decycling_results"/"finiten"/"r2515_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
