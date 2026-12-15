# -*- coding: utf-8 -*-
"""R2502-A driver: balanced tie-breaker extension and spectral balance bottleneck."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import sympy as sp
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2502-20261212.md"
EXPECTED="aebd830583f44cc7af7371ec307491f88d8b0f0979c0bd148cedbcbe1e75d07a"

def gates():
    base=json.loads((ROOT/"decycling_results/finiten/r2502_spectral_balance_probe.json").read_text(encoding="utf-8"))
    ref=json.loads((ROOT/"decycling_results/finiten/r2502_spectral_balance_refined.json").read_text(encoding="utf-8"))
    if any(r["inversions"]!=0 for r in base): raise AssertionError(base)
    if [r["n"] for r in ref]!=[1000,5000,10000]: raise AssertionError(ref)
    for r in ref:
        if r["mean_bias"]>0 or abs(r["weighted_bias"])>0.02: raise AssertionError(r)
    # Exact neighbor-update identity for a degree count vector.
    mu=sp.symbols("m0:6",nonnegative=True); S=sum(k*mu[k] for k in range(6)); J=sp.symbols("J",integer=True)
    def update(nu):
        out=[-1 if k==J else 0 for k in range(6)]
        for k in range(1,6): out[k-1]+=nu[k]; out[k]-=nu[k]
        return [sp.simplify(x) for x in out]
    excess=[k*mu[k]/S for k in range(6)]
    wrong=[mu[k]/sum(mu) for k in range(6)]
    if update(excess)==update(wrong): raise AssertionError("control")
    # The excess update is the negative degree-space drift divided by S.
    G=[k*mu[k]-(k+1)*mu[k+1] if k<5 else 5*mu[5] for k in range(6)]
    for k in range(6):
        if sp.simplify(update(excess)[k]+(1 if k==J else 0)+G[k]/S)!=0: raise AssertionError((k,update(excess)[k],G[k]/S))
    return {"base_probe":base,"refined_probe":ref,
            "symbolic":"neighbor update with excess law equals -G/S; using mu instead is rejected",
            "balanced_extension":"If the deleted max-degree vertex's neighbor-degree law converges to the excess law, the CoreHD degree-distribution ODE and stopping time are unchanged; hence the tie-breaker has the same fluid limit u_inf.",
            "remaining_lemma":"Prove degree-weighted spectral neighbor-law bias tends to zero whp on the ER 2-core; then R(G_n)=o(n) and spectral deletion has no rate-level gain."}

def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)

def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2502-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2502-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2502-A。P1a 未达成；CoreHD 流体极限可扩展到“邻居度律平衡”的最高度拆法；谱拆法的剩余义务被精确化为度加权邻居律偏差趋零。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2502-A：删除度 $J$ 顶点时，邻居度经验律 $\nu$ 给计数更新 $-e_J+\sum_k\nu_k(e_{k-1}-e_k)$；$\nu=k\mu_k/S$ 时等于 CoreHD 的 $-G/S$。谱拆法度逆 0，TV 略低于候选平均。
object=已证／已否：R2501-A 谱增益归约于并列拆法；R2500-A 谱构造；R2499-A 流体 HJB 判据；R2498-A 张量积极限。
object=下一动作：① 证明 ER 2-核上谱拆法的度加权邻居律偏差为 $o(1)$；若成立，谱删除无率级收益；② 证明或否证流体 HJB 系数不等式；③ 直接证明 $c=3$ 约化图 LP 极限。
object=禁止把 CoreHD 的均匀随机拆法定理直接套到任意偏置拆法；禁止把 TV 采样噪声当作偏差；禁止把平衡条件当作已证。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2502-A]
object=平衡最高度拆法的 CoreHD 扩展与谱邻居律平衡瓶颈；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=2-核度分布 $\mu$，$S=\sum_k k\mu_k$，$G_k=k\mu_k-(k+1)\mu_{k+1}$；删除度 $J=\max k$ 顶点，其邻居度经验律为 $\nu$。
exact=(i) 更新恒等式（PROVED）：删除的计数更新为 $-e_J+\sum_k\nu_k(e_{k-1}-e_k)$。若 $\nu_k=k\mu_k/S$（excess 律），则更新等于 $-G/S$；这正是 CoreHD 度分布 ODE 的邻居项。
exact=(ii) 平衡扩展（PROOF_CANDIDATE）：若沿流体时间，度加权 $\sum_tJ_t\lVert\nu_t-p_t\rVert_1=o(\sum_tJ_t)$，则 CoreHD 的确定性 ODE 与停止时间不变，拆法删除密度仍为 $u_\infty$。均匀随机最高度拆法满足平衡；任意偏置拆法不自动满足。
exact=(iii) 谱筛查（COMPUTATIONALLY_VERIFIED）：ER $n=1000,5000,10000$ 谱拆法度逆均为 0；谱／候选平均 TV 为 $0.2794/0.2985$、$0.2772/0.2795$、$0.2814/0.2952$，度加权偏差 $-0.0194,-0.0008,-0.0135$。TV 的采样噪声不可直接当作平衡证明。
exact=(iv) 精确剩余引理（PROOF_CANDIDATE）：证明谱拆法在 ER 2-核上的度加权邻居律偏差 whp 趋零；由 (ii) 得 $R(G_n)=o(n)$，从而谱删除不能率级改进 $u_\infty$。
residual=尚缺谱邻居律偏差的集中／ Lipschitz 估计；尚缺平衡扩展定理的全技术条件审计；P1a 数值窗口未变。
gate=research/r2502/finalize_r2502.py；research/r2502/spectral_balance_probe.py；research/r2502/spectral_balance_refined.py；decycling_results/finiten/r2502_spectral_balance_probe.json；decycling_results/finiten/r2502_spectral_balance_refined.json；decycling_results/finiten/r2502_gate.json；sympy 邻居更新、错律 control；文献 CoreHD arXiv:1806.03134 Theorem 1／II.A。
relation=把 R2501-A 的并列跨度问题改写为可测的邻居度律平衡条件，并给出通向 CoreHD 同一流体的严格扩展骨架。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-121（R2502-A）：任意最高度拆法的 CoreHD 流体极限需邻居度律平衡；谱拆法的度加权偏差趋零尚未证明。若证成，则 R(G_n)=o(n)，谱删除无率级收益。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2501 更新）：① 证明 ER 2-核最高度并列拆法跨度 $R(G_n)=o(n)$（GAP-120）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2502 更新）：① 证明谱拆法度加权邻居律偏差趋零，或构造不平衡拆法（GAP-121／GAP-120）；② 证明或否证流体 HJB 系数不等式（GAP-118）；③ 建立自由端口块计数／税（GAP-111）；④ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；⑤ 将级归约与块间隙定理推广至 $c\ge c_3$；⑥ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑦ $(L)$ 独立熵弧；⑧ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑨ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2502-A 审稿（PROOF_CANDIDATE）：档次为 CoreHD 流体扩展骨架加精确 ER 筛查；强项是邻居更新恒等式、错律 control、谱／候选 TV 对照和可测剩余引理。硬伤一是平衡扩展的全技术条件未独立审计；硬伤二是谱偏差集中估计缺失；硬伤三是 TV 采样噪声与真实偏差尚未完全分离。升档路径为谱主特征向量的统一集中不等式，或显式不平衡拆法反例；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2502" in line or "GAP-121" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2502"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2502-A 脚本（2026-12-12；平衡拆法扩展）

- r2502/spectral_balance_probe.py — 谱拆法邻居度律 TV 筛查。
- r2502/spectral_balance_refined.py — 谱／候选平均 TV 与度加权偏差。
- r2502/finalize_r2502.py — sympy 邻居更新、错律 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2502_spectral_balance_probe.json、r2502_spectral_balance_refined.json、r2502_gate.json。
- 口径：CoreHD 均匀随机拆法不自动覆盖偏置拆法；谱平衡仍待证明。
"""
    if "### R2502-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2502_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
if __name__=="__main__": main()
