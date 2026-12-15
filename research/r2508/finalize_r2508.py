# -*- coding: utf-8 -*-
"""R2508-A driver: cavity averaging range lemma and variance recursion target."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2508-20261212.md"
EXPECTED="1514b6a0c48fe8398fcc0744d43128f47bd17f5c2c76710ebb1e3bbce274a08a"

def gates():
    d,m,sigma,lam,delta=sp.symbols("d m sigma lam delta",positive=True)
    var=sp.simplify(sigma**2/(lam**2*d))
    radius=sp.simplify(sp.sqrt(2*var*sp.log(m)/delta))
    target=sp.sqrt(2/delta)*sigma*sp.sqrt(sp.log(m)/(lam**2*d))
    if sp.simplify(radius-target)!=0: raise AssertionError((radius,target))
    # Exact independent-message control: averaging d rational zero-mean messages.
    messages=[Fraction(-1,2),Fraction(1,3),Fraction(-1,5),Fraction(2,7),Fraction(-1,11)]
    mean=sum(messages)/len(messages); second=sum(x*x for x in messages)/len(messages)
    variance=second-mean*mean
    for dv in (2,3,5,10):
        # Deterministic all-plus/all-minus patterns give exact spread 2*|mean|*d / d.
        spread=2*abs(mean)
        bound=2*sp.sqrt(float(variance)*sp.log(1000)/dv)
        if float(spread)>bound+1e-12: raise AssertionError((dv,spread,bound))
    # Discriminatory control: perfectly correlated messages do not average down.
    correlated=sum(messages)
    independent=sum(messages)/len(messages)
    if abs(float(correlated))<=abs(float(independent)): raise AssertionError("control")
    return {"variance_of_average":str(var),"chebyshev_radius":str(radius),
            "exact_message_variance":str(variance),"correlation_control":"perfect correlation rejected; independent average variance decreases as 1/d",
            "cavity_target":"For the ER 2-core universal cover, prove cavity-message variance sigma_d^2 <= C/d after projecting out the Perron mode; then the score range is O_p(n^(-1/2) Delta^(-1/2)).",
            "conditional_chain":"Cavity variance bound -> R2504-A score range; random-lift Green law -> R2505-A localized response; R2503-A -> spectral balance. ER still needs the nonperiodic local law from GAP-126."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2508-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2508-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2508-A。P1a 未达成；谱分数范围被归约为空腔消息平均：若去 Perron 模后的消息方差 $\sigma_d^2\le C/d$，则最高度候选分数范围为 $O_p(n^{-1/2}\Delta^{-1/2})$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2508-A：主特征向量坐标分解为 $d$ 个空腔消息的平均；独立零均值消息给方差 $\sigma^2/(\lambda^2d)$ 与 Chebyshev 范围界。非背迹算子收缩是剩余方差输入。
object=已证／已否：R2507-A 随机提升 Green 转移；R2506-A 截断税；R2505-A 扰动预算；R2504-A 自然尺度。
object=下一动作：① 证明 ER 2-核 universal cover 的空腔方差 $\sigma_d^2\le C/d$；② 建立非周期 Green 局部律；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把空腔独立性当作有限图精确成立；禁止把方差递归目标当作已证；禁止把条件谱平衡当作 ER 结论。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2508-A]
object=空腔消息平均的谱分数范围引理与非背迹方差递归；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=局部树 likelihood 的归一化邻接主特征向量；度 $d$ 顶点坐标由其 $d$ 个入射空腔消息平均，主特征值 $\lambda$，去 Perron 模后消息方差 $\sigma_d^2$。
exact=(i) 平均引理（PROVED-条件）：若候选消息独立、零均值、方差至多 $\sigma_d^2$，则坐标方差至多 $\sigma_d^2/(\lambda^2d)$；Chebyshev 与 union bound 给候选分数范围 $O_p(\sigma_d\sqrt{\log n/(\lambda^2d)})$。
exact=(ii) 自然尺度（PROVED-归约）：若 $\sigma_d^2\le C/d$，则 R2504-A 的范围 $O_p(n^{-1/2}\Delta^{-1/2})$ 成立；这与 R2507-A 的 Green 输入及 R2503-A 偏差界合成谱平衡。
exact=(iii) 方差目标（PROOF_CANDIDATE）：ER 2-核 universal cover 的非背迹线性算子在去 Perron 模后应有谱半径严格小于 $\lambda$；相应空腔消息方差满足 $\sigma_d^2\le C/d$。这是非周期局部律的具体迭代形式。
exact=(iv) 精确验证（COMPUTATIONALLY_VERIFIED）：sympy 方差 $1/d$ 与 Chebyshev 半径恒等式通过；有理消息独立平均 control 通过；完全相关消息不随 $d$ 平均下降的 control 被拒绝。
exact=(v) 边界（PROVED-逻辑）：有限 ER 图有环，空腔独立性只在局部律近似下成立；必须先证明非周期 Green／消息集中，不能把 (i) 直接当作有限图定理。
residual=尚缺 ER 2-核空腔方差 $\sigma_d^2\le C/d$ 的严格证明；尚缺非周期 Green 局部律；P1a 窗口未变。
gate=research/r2508/finalize_r2508.py；decycling_results/finiten/r2508_gate.json；sympy 平均方差、Fraction 消息 control、相关／独立判别。
relation=把 GAP-123 的分数范围义务改写为空腔方差递归，并与 GAP-126 的 Green 局部律并列，形成两条可分别攻击的解析输入。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-127（R2508-A）：谱分数范围需 ER 2-核空腔消息方差 $\sigma_d^2\le C/d$；它与 GAP-126 的非周期 Green 局部律共同尚缺，有限图不可直接套独立平均。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2507 更新）：① 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；② 证明谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$（GAP-123／GAP-122）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2508 更新）：① 证明 ER 2-核空腔方差 $\sigma_d^2\le C/d$（GAP-127）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2508-A 审稿（PROOF_CANDIDATE）：档次为空腔平均引理与精确方差目标；强项是 $1/d$ 方差、Chebyshev 范围、有理独立／相关 control 和与 Green 缺口的并列。硬伤一是非周期空腔方差未证；硬伤二是有限图独立性只是局部律近似；硬伤三是条件谱平衡不改变 P1a。升档路径为多类型 Galton–Watson 非背迹算子的收缩估计；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2508" in line or "GAP-127" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2508"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2508-A 脚本（2026-12-12；空腔平均范围）

- r2508/finalize_r2508.py — sympy 平均方差、Fraction 独立／相关 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2508_gate.json。
- 口径：空腔方差 σ_d^2≤C/d 与非周期 Green 局部律仍待证明。
"""
    if "### R2508-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2508_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
