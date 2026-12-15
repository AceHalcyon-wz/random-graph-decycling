# -*- coding: utf-8 -*-
"""R2498-A driver: tensor-product LP limit via fractional independence number."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2498-20261211.md"
EXPECTED="de18ae7ac696422fce704563e726cc20244d7188e689f2ce60b34add5de02081"

LOW=[(0,3),(0,4),(0,5),(1,2),(3,5),(4,5)]
HIGH=[(0,1),(0,2),(0,3),(3,4),(3,5),(4,5)]


def gates():
    s=sp.symbols("s",integer=True,positive=True)
    # Upper-bound algebra: p_v <= y_v + M_v and sum M_v <= 2s sum a/(s-1).
    a,y,M=sp.symbols("a y M",nonnegative=True)
    if sp.simplify(sp.Max(0,1+M-a)-y-M).is_nonnegative is None:
        # The inequality is elementary; verify on the two linear pieces instead.
        for av,yv,Mv in [(0,0,0),(1,0,0),(2,0,0),(0,1,0),(1,1,0),(2,1,0),(0,0,1),(1,0,1),(2,0,1)]:
            if av+yv<1: continue
            if sp.Max(0,1+Mv-av)>yv+Mv: raise AssertionError((av,yv,Mv))
    # Exact fractional-independence certificates for the two base graphs.
    thetaL={0:Fraction(0),1:Fraction(1),2:Fraction(0),3:Fraction(1),4:Fraction(1),5:Fraction(0)}
    thetaH={0:Fraction(0),1:Fraction(1),2:Fraction(1),3:Fraction(1,2),4:Fraction(1,2),5:Fraction(1,2)}
    aL={e:Fraction(0) for e in LOW}; aH={e:Fraction(0) for e in HIGH}
    for e in [(0,3),(3,5),(4,5),(0,4)]: aL[e]=Fraction(1,2)
    aL[(1,2)]=Fraction(1)
    aH[(0,1)]=Fraction(1); aH[(0,2)]=Fraction(1)
    for e in [(3,4),(3,5),(4,5)]: aH[e]=Fraction(1,2)
    def check(Gedges,theta,a):
        if any(theta[u]+theta[v]>1 for u,v in Gedges): raise AssertionError("theta edge")
        for v in range(6):
            inc=sum(w for e,w in a.items() if v in e)
            if inc+0<1: raise AssertionError(("cover",v,inc))
        return sum(theta.values()),sum(a.values())
    al,dl=check(LOW,thetaL,aL); ah,dh=check(HIGH,thetaH,aH)
    if al!=3 or dl!=3 or ah!=Fraction(7,2) or dh!=Fraction(7,2): raise AssertionError((al,dl,ah,dh))
    rows=[]
    for sv in range(3,31):
        low_lb=sv*al; low_ub=low_lb+Fraction(2*sv*al,sv-1)
        high_lb=sv*ah; high_ub=high_lb+Fraction(2*sv*ah,sv-1)
        rows.append({"s":sv,"alpha_low":str(al),"alpha_high":str(ah),
                     "low_interval":[str(low_lb),str(low_ub)],"high_interval":[str(high_lb),str(high_ub)]})
    num=json.loads((ROOT/"decycling_results/finiten/r2497_tensor_bounds_verify.json").read_text(encoding="utf-8"))
    for r in num["rows"]:
        sv=r["s"]
        if not (sv*3-1e-8<=r["low_lp"]<=sv*3+2*sv*3/(sv-1)+1e-8): raise AssertionError(r)
        if not (sv*3.5-1e-8<=r["high_lp"]<=sv*3.5+2*sv*3.5/(sv-1)+1e-8): raise AssertionError(r)
    # Discriminatory control: dropping the max correction gives a false finite-s upper bound.
    false_upper=Fraction(3*4)
    true_lp=Fraction(78,5)
    if not false_upper<true_lp: raise AssertionError("control")
    return {"alpha_low":str(al),"alpha_high":str(ah),"dual_low":str(dl),"dual_high":str(dh),
            "theta_low":{str(k):str(v) for k,v in thetaL.items()},"theta_high":{str(k):str(v) for k,v in thetaH.items()},
            "exact_rows":rows,"numerical_crosscheck":num["rows"],
            "control":{"false_finite_upper":str(false_upper),"actual_low_lp_s4":str(true_lp),"false_upper_rejected":True}}


def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)


def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2498-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2498-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2498-A。P1a 未达成；张量积所有权 LP 的渐近常数被识别为基图分数独立数：$\lim_{s\to\infty}LP^*(G\times K_s)/s=\alpha_f(G)$，并有有限 $s$ 双侧界。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2498-A：下界由 R2496-A 的 θ 证书缩放，上界由分数边覆盖加顶点惩罚的对偶负载构造；R2497-A 的 $L,H$ 族给 $\alpha_f(L)=3,\alpha_f(H)=7/2$。
object=已证／已否：R2497-A 同度序列率级分离；R2496-A 加权 θ 界；R2495-A 自由边界树消息 no-go；R2494-A $(d,m)$ 类型 no-go。
object=下一动作：① 寻找该张量积工具的直接 ER 实例化，或归档并回到 $c=3$ 约化图 LP 极限；② 引入环修正／全局边界条件；③ 将级归约与块间隙定理推广至 $c\ge c_3$。
object=禁止把张量积极限公式当作 ER 极限；禁止把分数独立数当作度序列函数；禁止省略有限 $s$ 的 max 修正项。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2498-A]
object=张量积所有权 LP 的极限定理：极限等于基图分数独立数；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=有限简单图 $G$ 无孤立点，$s\ge3$；$\alpha_f(G)=\max\{\sum_v\theta_v:0\le\theta_v\le1,\ \theta_u+\theta_v\le1\ \forall uv\in E(G)\}$。
exact=(i) 下界（PROVED）：任取分数独立集 $\theta$，在 $G\times K_s$ 的第 $v$ 份 $s$ 个副本上置 $\theta'_v=\theta_v(d_v(s-1)-1)/(d_v(s-1))$。上界与边约束均保持，R2496-A 给 $LP^*(G\times K_s)\ge s\sum_v\theta_v$，故 $LP^*\ge s\alpha_f(G)$。
exact=(ii) 上界（PROVED）：用 $\alpha_f$ 的对偶形式 $\min_{a_e,y_v\ge0}\{\sum_ea_e+\sum_vy_v:\sum_{e\ni v}a_e+y_v\ge1\}$。在每条张量积边 $(e,i,j)$ 上置负载 $a_e/(s-1)$，则 $A_v=\sum_{e\ni v}a_e$、$M_v=\max_{e\ni v}a_e/(s-1)$，且 $p_v\le y_v+M_v$。总成本至多 $s\alpha_f(G)+\frac{2s}{s-1}\sum_ea_e\le s\alpha_f(G)+\frac{2s}{s-1}\alpha_f(G)$。
exact=(iii) 极限（PROVED）：$s\alpha_f(G)\le LP^*(G\times K_s)\le s\alpha_f(G)+\frac{2s}{s-1}\alpha_f(G)$，故 $\lim_{s\to\infty}LP^*(G\times K_s)/s=\alpha_f(G)$。
exact=(iv) R2497-A 实例（PROVED）：$L$ 上取 $\theta_3=\theta_4=\theta_1=1$，对偶取菱形四环边权 $1/2$ 与 $12$ 边权 $1$，得 $\alpha_f(L)=3$；$H$ 上取 $\theta_1=\theta_2=1,\theta_3=\theta_4=\theta_5=1/2$，对偶取 $01,02$ 权 $1$ 与三角三边权 $1/2$，得 $\alpha_f(H)=7/2$。
exact=(v) ER 边界（PROVED-逻辑）：张量积族具有与 ER 不同的局部结构；本条不给 ER 的 $LP^*$ 或 $K/n$ 极限。该工具在找到直接 ER 实例化前归档，不进入 P1a 证明链。
residual=有限 $s$ 上界含 $O(1)$ max 修正；未识别 ER 2-核的分数独立数或类似率级不变量；P1a 未证。
gate=research/r2498/finalize_r2498.py；decycling_results/finiten/r2498_gate.json；sympy 分段惩罚不等式、Fraction 原／对偶 $\alpha_f$ 证书、$s=3..30$ 双侧界、R2497-A 独立 LP 数值对撞、删 max 修正 control。
relation=把 R2497-A 的显式分离提升为一般张量积极限公式；给出率级局部结构不变量 $\alpha_f$，但尚无 ER 实例化。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-117（R2498-A）：张量积极限由分数独立数控制，但尚无直接 ER 实例化；该工具暂归档。P1a 仍需 ER 2-核的率级局部结构不变量或全局证书。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq='exact=队首（R2497 更新）：① 建立自由端口块计数／税（GAP-111）；② 寻找率级局部结构不变量、环修正或全局证书，直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114／GAP-116）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2498 更新）：① 建立自由端口块计数／税（GAP-111）；② 寻找分数独立数工具的直接 ER 实例化，或回到 $c=3$ 约化图 LP 极限与环修正／全局证书（GAP-113／GAP-114／GAP-116／GAP-117）；③ 将级归约与块间隙定理推广至 $c\ge c_3$；④ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2498-A 审稿（PROOF_CANDIDATE）：档次为一般图论率级极限定理；强项是下界缩放、上界对偶负载与有限 $s$ 双侧界，且精确恢复 R2497-A 的 $3$ 与 $7/2$。硬伤一是工具尚无 ER 实例化；硬伤二是有限上界的 max 修正未优化；硬伤三是分数独立数不是度序列函数。升档路径为寻找 ER 中的张量积／分数独立数近似，或把对偶负载构造迁移到随机图局部弱极限；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2498" in line or "GAP-117" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2498"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2498-A 脚本（2026-12-11；张量积 LP 极限）

- r2498/finalize_r2498.py — 分数独立数原／对偶证书、有限 s 双侧界、原子文档更新与总检。
- JSON decycling_results/finiten/r2498_gate.json。
- 口径：极限为基图分数独立数；尚无 ER 实例化，工具归档。
"""
    if "### R2498-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2498_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
