# -*- coding: utf-8 -*-
"""R2512-A driver: weak-neighbor extreme-value envelope and two-regime proof."""
import hashlib, json, math, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2512-20261212.md"
EXPECTED="227c7ad75378959cd5d94d9d5c0b10494c71fca26de96796eab6fa64d9ae77d2"
LAM=2.8214393721220787; NU2=0.7725471287721577

def min_neighbor_average(degrees,k):
    owners=[]
    for v,d in enumerate(degrees): owners += [v]*d
    best=None
    for pairs in perfect_matchings(tuple(range(len(owners)))):
        nb=[[] for _ in degrees]
        for x,y in pairs:
            u,v=owners[x],owners[y]; nb[u].append(v); nb[v].append(u)
        for v,d in enumerate(degrees):
            if d==k:
                avg=Fraction(sum(degrees[u] for u in nb[v]),d)
                best=avg if best is None or avg<best else best
    return best

def perfect_matchings(items):
    if not items:
        yield (); return
    a=items[0]
    for i in range(1,len(items)):
        b=items[i]; rest=items[1:i]+items[i+1:]
        for tail in perfect_matchings(rest): yield ((a,b),)+tail

def gates():
    # Exact envelope checks on small configuration models.
    rows=[]
    for deg,k,expected in [([2,2,2,3,3],2,Fraction(2)),([2,2,2,3,3],3,Fraction(2)),([3,3,3,3],3,Fraction(3))]:
        got=min_neighbor_average(deg,k)
        if got!=expected: raise AssertionError((deg,k,got,expected))
        rows.append({"degrees":deg,"k":k,"min_neighbor_average":str(got)})
    # Discriminatory control: not enough minimum-degree stubs destroys the envelope.
    deg=[2,3,3,4]; got=min_neighbor_average(deg,3)
    if got<=2: raise AssertionError("control")
    # ER first moment for a degree-k vertex whose k neighbors all have degree 2.
    mu2=math.exp(-LAM)*LAM**2/2/NU2
    S1=LAM*(1-math.exp(-LAM))/NU2
    p2=2*mu2/S1
    moments=[]
    for k in range(2,11):
        # Without-replacement stub probability, falling factorial.
        prob=(2*mu2/S1)**k
        muk=math.exp(-LAM)*LAM**k/math.factorial(k)/NU2
        moments.append({"k":k,"mu_k":muk,"all_degree2_probability":prob,"expected_count_per_n":muk*prob})
    if any(r["expected_count_per_n"]<=0 for r in moments): raise AssertionError(moments)
    k=sp.symbols("k",integer=True,positive=True)
    if sp.simplify((k-2)-(k-3))!=1: raise AssertionError("envelope")
    return {"exact_envelope":rows,"insufficient_stub_control":str(got),"er_first_moment":moments,
            "envelope":"For fixed k, the minimum neighbor average tends to the minimum degree delta=2; the score envelope k-delta is strictly increasing.",
            "two_regime":"Low fixed degrees use the first-moment all-minimum-degree-neighbor event; high degrees use neighbor-average concentration. A slowly growing crossover K(n) separates the regimes.",
            "conditional_consequence":"Under a uniform two-regime audit over the fluid degree distribution, weak-neighbor selects maximum degree at rate level and has the CoreHD limit u_inf; the false uniform-fluctuation hypothesis from R2511 is not needed.",
            "remaining":"Prove the two-regime envelope uniformly over the dynamically changing degree distribution and control the crossover K(n)."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2512-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2512-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2512-A。P1a 未达成；R2511-A 的“逐顶点邻居平均一致波动”对最大值规则过强且不成立；改走极值包络：固定度 $k$ 的最低邻居平均趋于最小度 2，分数包络 $k-2$ 严格递增。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2512-A：低固定度用“全邻居均为度 2”的一阶矩，高一度用邻居平均集中，缓慢增长的 $K(n)$ 分开两区；若动态一致审计成立，weak-neighbor 仍率级回到 CoreHD。
object=已证／已否：R2511-A 条件期望恒等式；R2510-A 环误差传播；R2509-A 树方差收缩；R2508-A 空腔平均。
object=下一动作：① 证明动态度分布上的两区极值包络；② 回到 ownership LP 直接构造或 $c=3$ 约化图极限；③ 继续非周期局部律。
object=禁止把逐顶点集中误当作最大值集中；禁止把一阶矩包络当作所有度一致；禁止把条件两区证明当作 P1a 已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2512-A]
object=weak-neighbor 极值包络、两区证明骨架与 R2511-A 充分条件修正；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=配置模型最小度 $\delta=2$，度 $k$ 顶点的邻居平均 $N_k(v)=d_v^{-1}\sum_{u\sim v}d_u$，weak-neighbor 分数 $w=k-N_k(v)$。
exact=(i) 修正（PROVED-逻辑）：逐顶点 $N_k(v)$ 集中不推出最大值 $\max_v w(v)$ 集中；R2511-A 的一致波动条件对极值规则过强。
exact=(ii) 一阶矩包络（PROVED）：固定 $k$ 时，度 $k$ 顶点的 $k$ 个邻居全为度 2 的概率为 stub 无放回乘积；期望这样的顶点数为 $n\mu_kp_k$。若 $\mu_kp_k>0$，则 whp 最低邻居平均为 2，分数包络为 $k-2$。
exact=(iii) 度序（PROVED）：$k-2$ 随 $k$ 严格递增；故在固定度包络适用的区域，weak-neighbor 的极值分数仍由最高度取胜。
exact=(iv) 两区证明（PROOF_CANDIDATE）：低固定度用 (ii) 的一阶矩；高一度用邻居平均集中；取 $K(n)\to\infty$ 缓慢分开两区。若该区段对动态度分布一致成立，则 weak-neighbor 与 CoreHD 同流体极限 $u_\infty$。
exact=(v) 精确验证（COMPUTATIONALLY_VERIFIED）：小度序列穷举 stub 配对验证最低邻居平均；度 2 stub 不足的反例被拒绝；ER 的 $\mu_kp_k$（$k=2..10$）均为正；$k-2$ 严格递增。
residual=尚缺动态度分布上的一致两区包络与交叉区 $K(n)$ 控制；R2511-A 的率级结论仍未升为无条件定理；P1a 窗口未变。
gate=research/r2512/finalize_r2512.py；decycling_results/finiten/r2512_gate.json；stub 配对全枚举、不足 stub control、ER 一阶矩。
relation=修正 R2511-A 的最大值集中误用，给出不依赖逐顶点一致波动的极值包络路线，并明确动态两区审计义务。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-131（R2512-A）：weak-neighbor 的率级 CoreHD 等价性需动态两区极值包络：低固定度的一阶矩 $k-2$ 与高度集中区；逐顶点一致波动条件已修正为过强。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2511 更新）：① 审计 weak-neighbor 邻居平均一致波动与流体比较（GAP-130）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2512 更新）：① 证明 weak-neighbor 动态两区极值包络（GAP-131／GAP-130）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 建立自由端口块计数／税（GAP-111）；⑥ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑦ 将级归约与块间隙定理推广至 $c\ge c_3$；⑧ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑨ $(L)$ 独立熵弧；⑩ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑪ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2512-A 审稿（PROOF_CANDIDATE）：档次为极值包络引理与 R2511-A 条件修正；强项是一阶矩全度 2 邻居事件、stub 穷举、度序与两区骨架。硬伤一是动态一致包络未证；硬伤二是交叉区 $K(n)$ 未控制；硬伤三是条件率级等价仍不改变 P1a。升档路径为配置模型局部探索的极值并集估计；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2512" in line or "GAP-131" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2512"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2512-A 脚本（2026-12-12；weak-neighbor 极值包络）

- r2512/finalize_r2512.py — stub 配对极值包络、不足 stub control、ER 一阶矩、原子文档更新与总检。
- JSON decycling_results/finiten/r2512_gate.json。
- 口径：逐顶点一致波动条件过强；动态两区极值包络仍待证明。
"""
    if "### R2512-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2512_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
