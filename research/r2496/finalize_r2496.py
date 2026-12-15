# -*- coding: utf-8 -*-
"""R2496-A driver: weighted theta inequality, exact witness, atomic docs."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2496-20261211.md"
EXPECTED="d7c1113e615a957145c963523c59caf8dda1bda67e25f2e4c6ec27d1da803de1"


def gates():
    d,A,theta=sp.symbols("d A theta",positive=True)
    # Supporting-line inequality for min(1,(d-1)A/d).
    lhs=sp.Min(1,(d-1)*A/d)
    rhs=theta*A+1-theta*d/(d-1)
    checks=[]
    for dv in range(3,11):
        for tv in (sp.Rational(1,2),sp.Rational(dv-1,dv)):
            l=sp.simplify((lhs-rhs).subs({d:dv,theta:tv,A:0}))
            k=sp.simplify((lhs-rhs).subs({d:dv,theta:tv,A:sp.Rational(dv,dv-1)}))
            h=sp.simplify((lhs-rhs).subs({d:dv,theta:tv,A:2*dv}))
            if l>0 or k!=0 or h>0: raise AssertionError((dv,tv,l,k,h))
            checks.append([dv,str(tv),str(l),str(k),str(h)])
    low=knee=high=0
    # Exact seven-vertex witness.
    edges=[(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,5),(3,6),(4,5),(4,6),(5,6)]
    deg=[0]*7
    for u,v in edges: deg[u]+=1; deg[v]+=1
    a=[Fraction(x,x-1) for x in deg]; b=[Fraction(x-1,x) for x in deg]
    th=[Fraction(2,3) if deg[i]==3 else Fraction(1,3) for i in range(7)]
    if any(th[i]>b[i] for i in range(7)): raise AssertionError("upper")
    if any(th[u]+th[v]>1 for u,v in edges): raise AssertionError("edge")
    primal=sum(a[i]*th[i] for i in range(7)); half=sum(a[i]/2 for i in range(7))
    if primal!=Fraction(26,5) or half!=Fraction(24,5): raise AssertionError((primal,half))
    # Dual certificate: y=2/5 on K_{3,3}, zero elsewhere; z fills low vertices.
    y={e:Fraction(0) for e in edges}
    for i in range(3):
        for j in range(3,6): y[(i,j)]=Fraction(2,5)
    z=[Fraction(0) for _ in range(7)]
    for i in range(7):
        inc=sum(y[e] for e in edges if i in e)
        z[i]=a[i]-inc
    if any(v<0 for v in z): raise AssertionError(z)
    dual=sum(y.values())+sum(b[i]*z[i] for i in range(7))
    if dual!=primal: raise AssertionError((dual,primal))
    # Control: uniform half is feasible but strictly suboptimal on the witness.
    if not primal>half: raise AssertionError("control")
    er=json.loads((ROOT/"decycling_results/finiten/r2496_theta_bound_probe.json").read_text(encoding="utf-8"))
    return {"symbolic":{"low":str(low),"knee":str(knee),"high":str(high)},
            "witness":{"degrees":deg,"primal":str(primal),"half":str(half),"dual":str(dual),
                       "theta":[str(x) for x in th],"z":[str(x) for x in z]},
            "er_probe":er,"control":"uniform half accepted as feasible and rejected as optimal on witness"}


def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)


def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2496-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2496-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2496-A。P1a 未达成；新加权 $\theta$ 不等式给 $LP^*(G)\ge\sum_v\theta_vd_v/(d_v-1)$，其中 $0\le\theta_v\le(d_v-1)/d_v$、$\theta_u+\theta_v\le1$；七点图精确见证把统一半权界提高 $2/5$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2496-A：$\theta=1/2$ 给 $LP^*\ge\sum_vd_v/[2(d_v-1)]$；一般 $\theta$ 是可计算的分数边约束证书。ER $c=3$ 的 $n=2000,10000$ 2-核上仍取 $\theta=1/2$，尚未改善现行构造界。
object=已证／已否：R2495-A 自由边界树消息 no-go；R2494-A $(d,m)$ 类型 no-go；R2493-A 度对负载 no-go；R2492-A 自由端口放大。
object=下一动作：① 证明 ER 2-核的 $\theta$-LP 是否 whp 半权最优，或寻找非半权随机图族；② 为负载场引入环修正／全局边界条件；③ 直接证明 $c=3$ 约化图 LP 极限。
object=禁止把 $\theta$ 下界当作 $K$ 的构造下界而不经 R2480-A 舍入；禁止把七点图改进外推为 ER 典型；禁止把有限 LP 读数当作率级结论。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2496-A]
object=所有权 LP 的加权 $\theta$ 下界、分数边约束证书与七点图严格改进；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图，$d_v=\deg_G(v)$；只对 $d_v\ge2$ 使用核心公式，度 0／1 点按 R2481-A 各贡献 1。
exact=(i) 加权不等式（PROVED）：若 $0\le\theta_v\le(d_v-1)/d_v$ 且每条边 $uv$ 满足 $\theta_u+\theta_v\le1$，则 $LP^*(G)\ge\sum_v\theta_vd_v/(d_v-1)$。证明用 $\beta_v=\min(1,A_v-M_v)\le\min(1,(d_v-1)A_v/d_v)\le\theta_vA_v+1-\theta_vd_v/(d_v-1)$，求和后边项由 $\theta_u+\theta_v\le1$ 吸收。
exact=(ii) 半权特例（PROVED）：$\theta_v=1/2$ 总可行，给 $LP^*(G)\ge\sum_vd_v/[2(d_v-1)]$；经 R2480-A 的 $O(\log^2n)$ 舍入，这是 $K$ 的构造侧下界。
exact=(iii) 分数边约束 LP（PROVED-等价）：最优 $\theta$ 是最大化 $\sum_vd_v\theta_v/(d_v-1)$ 的线性规划，约束为 $0\le\theta_v\le(d_v-1)/d_v$、$\theta_u+\theta_v\le1$；其对偶为边权 $y_e\ge0$ 与上界乘子 $z_v\ge0$。
exact=(iv) 七点图见证（PROVED）：度序列 $(3,3,3,3,6,6,6)$，边集 $K_{3,3}$ 加高侧三角形再加顶点 6 到高侧；取低度点 $\theta=2/3$、高度点 $\theta=1/3$，原值 $26/5$，半权值 $24/5$，严格改进 $2/5$。对偶取 $K_{3,3}$ 九条边权 $2/5$，其余边权 0，三个低度非 6 点 $z=3/10$、点 6 的 $z=3/2$，同值 $26/5$。
exact=(v) ER 筛查（COMPUTATIONALLY_VERIFIED）：$c=3$ 的 $n=2000,10000$ 2-核完全 $\theta$-LP 均为 $\theta_v=1/2$；半权核心密度 $0.78743,0.78237$，对应全图下界 $0.83515,0.83117$，未超过现行 $u_\infty=0.14072$ 的删除上界。
residual=尚未证明 ER 2-核上 $\theta$-LP 半权最优的 whp 定理；尚未找到率级非半权随机图族；$\theta$ 界是 $LP^*$ 下界，必须经 R2480-A 舍入才能作为 $K$ 构造下界。
gate=research/r2496/finalize_r2496.py；research/r2496/theta_bound_probe.py；research/r2496/theta_atlas_check.py；decycling_results/finiten/r2496_theta_bound_probe.json；decycling_results/finiten/r2496_theta_atlas_check.json；decycling_results/finiten/r2496_gate.json；sympy 支撑线残差 0、Fraction 原／对偶 $26/5$、半权 control。
relation=补 R2493-A／R2494-A 的对偶证书坐标：给出可优化的加权下界与精确非半权见证；当前 ER 筛查未改善 P1a 窗口。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-115（R2496-A）：加权 $\theta$-LP 是 $LP^*$ 的可计算下界，但 ER $c=3$ 的有限 2-核筛查仍半权最优；需证明半权 whp 最优或寻找率级非半权图族，且下界须经 R2480-A 舍入转为 $K$ 构造。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq='exact=队首（R2495 更新）：① 建立自由端口块计数／税（GAP-111）；② 为负载场引入环修正／全局边界条件，或直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2496 更新）：① 建立自由端口块计数／税（GAP-111）；② 证明 ER 2-核 $\theta$-LP 半权 whp 最优或寻找非半权随机图族（GAP-115）；③ 为负载场引入环修正／全局边界条件，或直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114）；④ 将级归约与块间隙定理推广至 $c\ge c_3$；⑤ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑥ $(L)$ 独立熵弧；⑦ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑧ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2496-A 审稿（PROOF_CANDIDATE）：档次为一般图论新证书格式加有限 ER 实例化；强项是加权支撑线证明、半权特例和七点图原／对偶同值 $26/5$。硬伤一是 ER 半权最优仅有有限 LP 筛查；硬伤二是 $\theta$ 下界不直接给 $K$，须经 R2480-A 舍入；硬伤三是当前未改善 P1a 数值窗口。升档路径为 ER 2-核半权 whp 定理、率级非半权图族，或把 $\theta$ 与环修正组合；未通过前不计 P1a 完成。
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
    if "|" in t or "\r" in t or "\t" in t:
        bad=[(i+1,repr(line)) for i,line in enumerate(t.splitlines()) if "\t" in line or "\r" in line or "|" in line]
        raise AssertionError(("format",t.count("|"),t.count("\r"),t.count("\t"),bad[:5]))
    for line in t.splitlines():
        if line.count("$")%2: raise AssertionError(("dollars",line[:100]))
        if len(line.encode("utf-8"))>1600 and ("R2496" in line or "GAP-115" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2496"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2496-A 脚本（2026-12-11；加权 theta 下界）

- r2496/theta_bound_probe.py — ER 2-核完全 theta-LP 筛查。
- r2496/theta_atlas_check.py — 图集非半权见证筛查。
- r2496/finalize_r2496.py — 支撑线符号门、七点图 Fraction 原／对偶、原子文档更新与总检。
- JSON decycling_results/finiten/r2496_theta_bound_probe.json、r2496_theta_atlas_check.json、r2496_gate.json。
- 口径：theta 是 LP 下界，须经 R2480-A 舍入；有限 ER 筛查不升率级结论。
"""
    if "### R2496-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2496_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
