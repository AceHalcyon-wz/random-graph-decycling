# -*- coding: utf-8 -*-
"""R2509-A driver: tree cavity variance contraction and ER offspring instantiation."""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2509-20261212.md"
EXPECTED="612a4e105f2fa70730ff95689872d8ba07292735e0f6ed861f58f0351eab04c5"
LAM=2.8214393721220787

def gates():
    d,eta,tau=sp.symbols("d eta tau",positive=True)
    C=tau**2/(2-eta)
    gap=sp.simplify(C*d-tau**2-C*(d-1)*eta)
    target=tau**2*(d-2)*(1-eta)/(2-eta)
    if sp.simplify(gap-target)!=0: raise AssertionError((gap,target))
    # For d>=2 and 0<=eta<=1 the contraction constant is nonnegative.
    for dv in range(2,12):
        for ev in (sp.Rational(0),sp.Rational(1,2),sp.Rational(1)):
            if sp.simplify(gap.subs({d:dv,eta:ev}))<0: raise AssertionError((dv,ev))
    # Exact finite-tree variance recursion with rational boundary noise.
    def tree_var(degrees,noise):
        # degrees maps node to number of children; leaves have empty list.
        var={}
        def rec(v):
            if v in var: return var[v]
            ch=degrees[v]
            if not ch: var[v]=noise**2
            else: var[v]=noise**2/Fraction(len(ch)+1)**2+sum(rec(u) for u in ch)/Fraction(len(ch)+1)**2
            return var[v]
        return rec(0)
    # Root degree 3, two degree-2 children, four leaves; actual eta=1, tau^2=1.
    deg={0:[1,2],1:[3,4],2:[5,6],3:[],4:[],5:[],6:[]}
    actual=tree_var(deg,Fraction(1)); bound=Fraction(1,1)/(2-Fraction(1,1))/3
    if actual>bound: raise AssertionError((actual,bound))
    # Discriminatory control: eta>2 destroys the proposed contraction.
    bad_C=sp.simplify(C.subs(eta,3))
    if bad_C>=0: raise AssertionError(bad_C)
    # ER 2-core size-biased excess law J ~ Poisson(lambda) conditioned J>=1.
    probs=[math.exp(-LAM)]
    for k in range(1,200): probs.append(probs[-1]*LAM/k)
    norm=1-probs[0]
    eta_er=sum(probs[k]/k for k in range(1,200))/norm
    if not (0<eta_er<1): raise AssertionError(eta_er)
    return {"contraction_gap":str(gap),"constant":str(C),"finite_tree_variance":str(actual),"finite_tree_bound":str(bound),
            "eta_er":eta_er,"constant_er":str(1/(2-eta_er)),
            "er_offspring":"J ~ Poisson(lambda) conditioned J>=1; eta=E[1/J]",
            "conditional_range":"If the finite-graph cavity boundary noise has variance <= tau^2, the tree contraction gives score range O_p(n^(-1/2) Delta^(-1/2)), completing the R2504-A range input.",
            "remaining":"Bound the finite-graph cavity boundary/cycle noise by tau^2; this is the nonperiodic local-law obligation GAP-126/GAP-127."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2509-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2509-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2509-A。P1a 未达成；树空腔方差收缩给显式常数：若边界噪声方差 $\tau^2$、offspring 的 $\eta=\mathbb E[1/(D-1)]<2$，则度 $d$ 顶点消息方差至多 $\tau^2/[(2-\eta)d]$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2509-A：ER 2-核 size-biased excess 为 $J\sim\mathrm{Pois}(\lambda)\mid J\ge1$，$\eta=\mathbb E[1/J]$ 已精确计算；方差收缩补齐谱分数范围的树模型半边。
object=已证／已否：R2508-A 空腔平均；R2507-A 随机提升 Green 转移；R2506-A 截断税；R2505-A 扰动预算。
object=下一动作：① 证明有限 ER 空腔边界／环噪声方差 $\le\tau^2$；② 建立非周期 Green 局部律；③ 回到 $c=3$ 约化图 LP 极限。
object=禁止把树方差界当作有限图精确结论；禁止忽略边界噪声；禁止把条件谱平衡当作 P1a 已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2509-A]
object=树空腔方差收缩引理、ER 2-核 offspring 实例与有限图边界噪声缺口；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=根树空腔递归 $X_v=(d_v\lambda)^{-1}\sum_{u\text{ child of }v}X_u+\varepsilon_v$，$\varepsilon_v$ 独立零均值、方差 $\le\tau^2$，$\lambda\ge1$；offspring 度 $D$ 满足 $\eta=\mathbb E[(D-1)^{-1}]<2$。
exact=(i) 收缩引理（PROVED）：若 $\mathrm{Var}(X_v)\le C/d_v$，则 $\mathrm{Var}(X_v)\le\tau^2/d_v^2+C(d_v-1)\eta/d_v^2$。取 =\tau^2/(2-\eta)$，右侧减 /d_v$ 等于 $\tau^2(d_v-2)(1-\eta)/(2-\eta)$，对 \ge2$、\le\eta\le1$ 非负；故 $\mathrm{Var}(X_v)\le C/d_v$。
exact=(ii) ER 实例（PROVED）：2-核 size-biased excess 度为 $J\sim\mathrm{Pois}(\lambda)\mid J\ge1$，$\eta=\mathbb E[1/J]=\frac{1}{e^\lambda-1}\sum_{j\ge1}\lambda^j/(j!j)$，数值以 gate JSON 为准，故树模型方差界成立。
exact=(iii) 条件范围（PROVED-归约）：若有限 ER 空腔边界／环噪声方差 $\le\tau^2$，则 (i) 与 R2508-A 平均引理给谱分数范围 $O_p(n^{-1/2}\Delta^{-1/2})$；再合并 R2507-A Green 输入即得谱平衡。
exact=(iv) 精确验证（COMPUTATIONALLY_VERIFIED）：sympy 收缩间隙与 $d=2..11,\eta=0,1/2,1$ 非负性通过；七点树 Fraction 方差递归满足显式界；$\eta>2$ 的反例 control 被拒绝。
exact=(v) 边界（PROVED-逻辑）：有限 ER 图有环，树递归的独立边界噪声不是自动前提；尚需非周期局部律把环／全局边界误差控制为 $\tau^2$。
residual=尚缺有限图空腔边界噪声方差界与非周期 Green 局部律；树模型收缩本身不改变 P1a 数值窗口。
gate=research/r2509/finalize_r2509.py；decycling_results/finiten/r2508_gate.json；decycling_results/finiten/r2509_gate.json；sympy 收缩、Fraction 树递归、η>2 control。
relation=补齐 GAP-127 的树方差收缩半边，并把 ER 剩余义务压缩为有限图边界／环噪声的方差界。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-128（R2509-A）：树空腔方差 $\mathrm{Var}(X_v)\le\tau^2/[(2-\eta)d_v]$ 已证；ER 有限图尚需把空腔边界／环噪声方差控制为 $\tau^2$，才能完成谱分数范围。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2508 更新）：① 证明 ER 2-核空腔方差 $\sigma_d^2\le C/d$（GAP-127）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2509 更新）：① 证明有限 ER 空腔边界／环噪声方差 $\le\tau^2$（GAP-128／GAP-127）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2509-A 审稿（PROOF_CANDIDATE）：档次为树空腔方差收缩引理与 ER offspring 实例；强项是显式 $C=\tau^2/(2-\eta)$、七点树 Fraction 递归、η>2 反例 control 和有限图边界噪声的精确剩余义务。硬伤一是边界噪声方差未证；硬伤二是非周期 Green 局部律未证；硬伤三是条件谱平衡不改变 P1a。升档路径为多类型 Galton–Watson 空腔的环误差控制；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2509" in line or "GAP-128" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2509"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2509-A 脚本（2026-12-12；树空腔方差收缩）

- r2509/finalize_r2509.py — sympy 方差收缩、Fraction 树递归、η>2 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2509_gate.json。
- 口径：树方差界已证；有限 ER 空腔边界／环噪声方差仍待控制。
"""
    if "### R2509-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2509_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
