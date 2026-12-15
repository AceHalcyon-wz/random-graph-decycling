# -*- coding: utf-8 -*-
"""R2511-A driver: weak-neighbor mean-field degree order and CoreHD limit."""
import hashlib, itertools, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2511-20261212.md"
EXPECTED="7a3eca0360acad76dee5e6d421623b3c5390557f07dae593fda1e26a5aa3e06a"

def pairing_conditional_averages(degrees):
    owners=[]
    for v,d in enumerate(degrees): owners += [v]*d
    if len(owners)%2: return None
    total={d:Fraction(0) for d in set(degrees) if d}; count={d:0 for d in set(degrees) if d}
    for pairs in perfect_matchings(tuple(range(len(owners)))):
        nb=[[] for _ in degrees]
        for x,y in pairs:
            u,v=owners[x],owners[y]; nb[u].append(v); nb[v].append(u)
        for v,d in enumerate(degrees):
            if d:
                total[d] += Fraction(sum(degrees[u] for u in nb[v]),d); count[d] += 1
    return {d:total[d]/count[d] for d in total}

def perfect_matchings(items):
    if not items:
        yield (); return
    a=items[0]
    for i in range(1,len(items)):
        b=items[i]
        rest=items[1:i]+items[i+1:]
        for tail in perfect_matchings(rest): yield ((a,b),)+tail

def gates():
    # Conditional expectation identity on exact small configuration models.
    rows=[]
    for deg in ([2,2,2],[2,2,2,2],[2,2,2,2,2,2],[2,2,2,3,3]):
        avg=pairing_conditional_averages(deg); S1=sum(deg); S2=sum(d*d for d in deg)
        for k,val in avg.items():
            expected=Fraction(S2-k,S1-1)
            if val!=expected: raise AssertionError((deg,k,val,expected))
        rows.append({'degrees':deg,'conditional':{str(k):str(v) for k,v in avg.items()},'formula':'(S2-k)/(S1-1)'})
    # Discriminatory control: the naive mean S1/n is generally wrong.
    deg=[2,2,2,3,3]; wrong=Fraction(sum(deg),len(deg)); right=Fraction(sum(d*d for d in deg)-2,sum(deg)-1)
    if wrong==right: raise AssertionError("control")
    probe=json.loads((ROOT/"decycling_results/finiten/r2511_weak_neighbor_probe.json").read_text(encoding="utf-8"))
    inv=json.loads((ROOT/"decycling_results/finiten/r2511_weak_inversion_probe.json").read_text(encoding="utf-8"))
    if any(r["weak"]>r["degree"] for r in probe): raise AssertionError(probe)
    return {"pairing_checks":rows,"wrong_mean_control":{"naive":str(wrong),"correct":str(right)},
            "finite_probe":probe,"inversion_probe":inv,
            "mean_field_identity":"E[d_v - (1/d_v) sum_{u~v} d_u | d_v=k] = k - (S2-k)/(S1-1)",
            "conditional_theorem":"Since k - (S2-k)/(S1-1) = S1/(S1-1)(k-S2/S1) is strictly increasing in k, the weak-neighbor rule has the same max-degree CoreHD fluid ODE and stopping time, hence deletion density u_inf, under the standard configuration-model fluid concentration.",
            "remaining":"Audit the uniform neighbor-average fluctuation and the fluid-limit comparison; finite gains and below-maximum choices are consistent with sublinear fluctuation effects."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2511-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2511-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2511-A。P1a 未达成；文献 weak-neighbor 删除规则的条件期望为 $k-(S_2-k)/(S_1-1)$，严格随度 $k$ 递增，因此在配置模型流体极限中回到最高度 CoreHD ODE，率级删除密度仍为 $u_\infty$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2511-A：ER 有限扫描 weak-neighbor 常优于最高度 1–9 个顶点，但 $n=5000$ 有 $458/700$ 步选择低于最高度；这些是邻居平均波动，不是率级改进的证据。
object=已证／已否：R2510-A 环误差传播；R2509-A 树方差收缩；R2508-A 空腔平均；R2507-A 随机提升 Green 转移。
object=下一动作：① 审计 weak-neighbor 的均匀波动与流体比较；② 回到 ownership LP 的直接构造或 $c=3$ 约化图极限；③ 继续非周期局部律。
object=禁止把有限 weak-neighbor 增益当作 $u_\infty$ 改进；禁止把条件期望恒等式当作有限图逐点度序；禁止忽略低度阶段的波动。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2511-A]
object=weak-neighbor 删除的条件期望度序、CoreHD 同流体极限与有限 ER 筛查；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=配置模型度序列 $d_1,\ldots,d_n$，$S_1=\sum_i d_i$、$S_2=\sum_i d_i^2$；weak-neighbor 分数 $w(v)=d_v-d_v^{-1}\sum_{u\sim v}d_u$。
exact=(i) 恒等式（PROVED）：在均匀配置模型中 $\mathbb E[w(v)\mid d_v=k]=k-(S_2-k)/(S_1-1)$。排除同一条 stub 后，条件邻居平均为 $(S_2-k)/(S_1-1)$。
exact=(ii) 均值度序（PROVED）：$k-(S_2-k)/(S_1-1)$ 等于 $\frac{S_1}{S_1-1}(k-S_2/S_1)$，随 $k$ 严格递增；故 weak-neighbor 的确定性平均场版本每步选择最高度，与 CoreHD 相同。
exact=(iii) 率级结论（PROOF_CANDIDATE）：若配置模型邻居平均波动在流体时间上一致趋零，则 weak-neighbor 与 CoreHD 的度分布 ODE 及停止时间相同，删除密度均为 $u_\infty$；有限增益不是率级改进。
exact=(iv) ER 筛查（COMPUTATIONALLY_VERIFIED）：$n=500,1000,2000$ 的 9 例中 weak-neighbor 不劣于最高度，增益 0–6；$n=5000$ 两例增益 4、9。度逆筛查 $n=1000,5000$ 分别为 38／137、458／700，说明规则确实常选低于最高度。
exact=(v) 精确验证（COMPUTATIONALLY_VERIFIED）：四组小度序列穷举全部 stub 配对，条件邻居平均精确等于 $(S_2-k)/(S_1-1)$；朴素均值 $S_1/n$ control 被拒绝。
residual=尚缺 weak-neighbor 邻居平均的一致波动估计与完整流体比较；尚缺低度阶段误差控制；P1a 数值窗口未变。
gate=research/r2511/finalize_r2511.py；research/r2511/weak_neighbor_probe.py；research/r2511/weak_inversion_probe.py；decycling_results/finiten/r2511_weak_neighbor_probe.json；decycling_results/finiten/r2511_weak_inversion_probe.json；decycling_results/finiten/r2511_gate.json；stub 配对全枚举、错均值 control。
relation=用严格条件期望恒等式解释并排除 weak-neighbor 的有限改进，确认其率级目标仍是 CoreHD $u_\infty$，把注意力转回真正的非流体构造。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-130（R2511-A）：weak-neighbor 条件期望为 $k-(S_2-k)/(S_1-1)$，均值场回到最高度；需审计邻居平均一致波动才能把同流体极限升为无条件率级定理。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2510 更新）：① 证明动态最高度候选局部无环距离 $g=\omega(\log n)$ 与非背迹收缩（GAP-129／GAP-128）；② 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；③ 证明或否证流体 HJB 系数不等式（GAP-118）；④ 建立自由端口块计数／税（GAP-111）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2511 更新）：① 审计 weak-neighbor 邻居平均一致波动与流体比较（GAP-130）；② 证明动态最高度候选局部无环距离与非背迹收缩（GAP-129／GAP-128）；③ 建立非周期有界度配置模型 entrywise Green 局部律（GAP-126／GAP-125／GAP-124）；④ 证明或否证流体 HJB 系数不等式（GAP-118）；⑤ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑥ 将级归约与块间隙定理推广至 $c\ge c_3$；⑦ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑧ $(L)$ 独立熵弧；⑨ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑩ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2511-A 审稿（PROOF_CANDIDATE）：档次为配置模型恒等式与流体 no-go；强项是 stub 配对全枚举、严格度序、有限 weak-neighbor 改进与度逆扫描。硬伤一是一致波动与低度阶段误差未证；硬伤二是条件期望不直接给有限图逐点结论；硬伤三是率级 no-go 不改变 P1a。升档路径为配置模型邻居平均的均匀集中与流体稳定性；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2511" in line or "GAP-130" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2511"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2511-A 脚本（2026-12-12；weak-neighbor 均值度序）

- r2511/weak_neighbor_probe.py — weak-neighbor 与最高度删除对照。
- r2511/weak_inversion_probe.py — 低于最高度选择计数。
- r2511/finalize_r2511.py — stub 配对全枚举、错均值 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2511_weak_neighbor_probe.json、r2511_weak_inversion_probe.json、r2511_gate.json。
- 口径：条件期望度序成立；一致波动与流体比较仍待审计。
"""
    if "### R2511-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2511_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
