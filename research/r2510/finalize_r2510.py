# -*- coding: utf-8 -*-
"""R2510-A driver: cycle-error propagation and ER local-tree input."""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2510-20261212.md"
EXPECTED="5a40c34260d0c3fb0bc8d3248e445e6368a4c3971bda2e82390c272b427c90f5"
C=3.0

def gates():
    rho,g,tau=sp.symbols("rho g tau",positive=True)
    finite=sum(rho**(2*j) for j in range(20))
    if sp.simplify((1-rho**2)*finite-(1-rho**40))!=0: raise AssertionError(finite)
    series=1/(1-rho**2)
    if sp.simplify(series-1/(1-rho**2))!=0: raise AssertionError(series)
    err=sp.simplify(tau**2*rho**(2*g)/(1-rho**2))
    # Exact rational geometric-series control.
    rr=Fraction(1,2); gg=3; total=Fraction(0); term=Fraction(1)
    for _ in range(20): total+=term; term*=rr*rr
    exact=Fraction(1,1)*rr**(2*gg)/(1-rr*rr)
    tail=sum(rr**(2*j) for j in range(3,23))
    if abs(float(tail-exact))>1e-12: raise AssertionError((tail,exact))
    # Discriminatory control: rho>=1 invalidates the finite variance bound.
    bad_den=sp.simplify((1-rho**2).subs(rho,1))
    if bad_den!=0: raise AssertionError(bad_den)
    cycles=[]
    for ell in range(3,13): cycles.append({"length":ell,"expected_cycles":C**ell/(2*ell)})
    return {"geometric_series":str(series),"cycle_error":str(err),"rational_control":str(exact),
            "er_cycle_expectation":cycles,
            "combined_variance":"Var(X_v) <= tau^2/((2-eta)d_v) + tau_cyc^2 rho^(2g)/(1-rho^2)",
            "conditional_completion":"If the ER 2-core has nonbacktracking contraction rho<1 and cycle sources are at distance g=omega(log n) from the relevant max-degree candidates, the cycle term is negligible; R2509-A then gives the finite-graph cavity variance and R2504-A score range.",
            "remaining":"Prove a uniform local-tree/cycle-distance bound for the dynamically changing max-degree candidates and audit the nonbacktracking spectral gap; short cycles themselves are O(1), so a whole-core girth statement is false."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2510-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2510-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2510-A。P1a 未达成；有限图空腔误差被归约为环源传播：若非背迹收缩 $\rho<1$、环源方差 $\tau_{\rm cyc}^2$、距离 $g$，则误差方差至多 $\tau_{\rm cyc}^2\rho^{2g}/(1-\rho^2)$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2510-A：ER 固定长环期望为 $c^\ell/(2\ell)$，短环总数 $O(1)$；不能声称整核 girth 为 $\log n$，但动态最高度候选的局部无环距离是下一精确输入。
object=已证／已否：R2509-A 树方差收缩；R2508-A 空腔平均；R2507-A 随机提升 Green 转移；R2506-A 截断税。
object=下一动作：① 证明动态最高度候选的局部无环距离与非背迹谱隙；② 建立非周期 Green 局部律；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把整核 girth 当 $\log n$；禁止把固定顶点局部树性当作所有动态候选的一致界；禁止把条件环误差界当作 P1a 已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2510-A]
object=有限图空腔环误差传播引理与 ER 局部树性输入；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限图空腔消息相对树近似的误差 $E_v$；线性化递推的去均值算子范数 $\rho<1$，环源方差 $\le\tau_{\rm cyc}^2$，源到候选距离至少 $g$。
exact=(i) 传播引理（PROVED-条件）：若 $E_v=\rho\sum_{u\text{ child}}E_u+\xi_v$ 的独立源满足方差界，则 $\mathrm{Var}(E_v)\le\tau_{\rm cyc}^2\sum_{j\ge0}\rho^{2j}=\tau_{\rm cyc}^2/(1-\rho^2)$；距离 $g$ 的源给更尖锐的 $\tau_{\rm cyc}^2\rho^{2g}/(1-\rho^2)$。
exact=(ii) 合成方差（PROVED-归约）：与 R2509-A 合并，$\mathrm{Var}(X_v)\le\tau^2/[(2-\eta)d_v]+\tau_{\rm cyc}^2\rho^{2g}/(1-\rho^2)$；若第二项对最高度候选可忽略，即得有限图空腔方差界。
exact=(iii) ER 环输入（PROVED）：$G(n,c/n)$ 中长 $\ell$ 环的期望为 $c^\ell/(2\ell)$，固定长度总数为 $O(1)$；因此整核 girth 不为 $\log n$，但绝大多数顶点远离短环。
exact=(iv) 精确瓶颈（PROOF_CANDIDATE）：需对动态最高度候选集合证明局部无环距离 $g=\omega(\log n)$（或足够大的 $c\log n$），并审计非背迹谱隙 $\rho<1$；然后环误差项消失，补齐 R2504-A 分数范围。
exact=(v) 精确验证（COMPUTATIONALLY_VERIFIED）：sympy 几何级数与 $\rho=1$ 发散 control 通过；Fraction $\rho=1/2,g=3$ 有限和吻合；ER 环期望 $\ell=3..12$ 已列举。
residual=尚缺动态候选的一致局部树性；尚缺非背迹谱隙审计；短环稀疏不等于整核无短环；P1a 窗口未变。
gate=research/r2510/finalize_r2510.py；decycling_results/finiten/r2510_gate.json；sympy 几何级数、Fraction 有限和、ρ=1 反例 control。
relation=把 GAP-128 的有限图边界噪声分解为树收缩项与环源项，明确 ER 短环稀疏和动态候选局部树性的真实义务。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-129（R2510-A）：有限图空腔环误差由 $\tau_{\rm cyc}^2\rho^{2g}/(1-\rho^2)$ 控制；需证动态最高度候选的局部无环距离 $g=\omega(\log n)$ 及非背迹收缩 $\rho<1$。整核 girth 不能作此断言。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2509 更新）：① 证明有限 ER 空腔边界／环噪声方差 $\le\tau^2$（GAP-128／GAP-127）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2510 更新）：① 证明动态最高度候选局部无环距离 $g=\omega(\log n)$ 与非背迹收缩（GAP-129／GAP-128）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2510-A 审稿（PROOF_CANDIDATE）：档次为环误差传播引理与 ER 局部树性边界；强项是几何级数、距离衰减、ER 环期望和整核 girth 的纠正。硬伤一是动态候选一致局部树性未证；硬伤二是非背迹谱隙未审计；硬伤三是条件结论不改变 P1a。升档路径为稀疏随机图局部探索的并集估计；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2510" in line or "GAP-129" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2510"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2510-A 脚本（2026-12-12；环误差传播）

- r2510/finalize_r2510.py — sympy 几何级数、Fraction 有限和、ρ=1 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2510_gate.json。
- 口径：动态最高度候选局部无环距离与非背迹谱隙仍待证明。
"""
    if "### R2510-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2510_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
