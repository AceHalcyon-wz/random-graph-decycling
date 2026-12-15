# -*- coding: utf-8 -*-
"""R2499-A driver: fluid-control HJB criterion and atomic docs."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2499-20261211.md"
EXPECTED="1839aba452069f0977138cdf04a444e4445214d137c54d61a58efe4ef566031e"


def gates():
    u=sp.symbols("u0:5",nonnegative=True); lam=sp.symbols("l0:5"); k=sp.symbols("k0:5",integer=True,nonnegative=True)
    D,C=sp.symbols("D C",positive=True)
    jbar=sum(k[i]*u[i] for i in range(5))
    H=1-sum(lam[i]*u[i] for i in range(5))-jbar*C
    coeff=[sp.expand(H).coeff(u[i]) for i in range(5)]
    expected=[-lam[i]-k[i]*C for i in range(5)]
    if any(sp.simplify(coeff[i]-expected[i])!=0 for i in range(5)): raise AssertionError(coeff)
    # At the max-degree control J, H=0 gives lambda_J+J C=1.
    J=sp.symbols("J",integer=True,positive=True)
    hjb=sp.simplify(H.subs({u[0]:0,u[1]:0,u[2]:0,u[3]:0,u[4]:1}))
    if sp.simplify(hjb-(1-lam[4]-k[4]*C))!=0: raise AssertionError(hjb)
    probe=json.loads((ROOT/"decycling_results/finiten/r2499_fluid_optimality_probe.json").read_text(encoding="utf-8"))
    clean=[r for r in probe["rows"] if 0.005<r["t"]<0.13]
    if not clean: raise AssertionError("no clean rows")
    for r in clean:
        if r["argmax_degree"]!=r["J"]: raise AssertionError(r)
        if r["max_coefficient"]>1.001: raise AssertionError(r)
        if abs(r["hjb_at_J"]-1)>0.001: raise AssertionError(r)
    # Discriminatory control: the wrong sign in the drift term changes the coefficient.
    wrong=sp.expand(1-sum(lam[i]*u[i] for i in range(5))+jbar*C).coeff(u[0])
    if sp.simplify(wrong-(-lam[0]+k[0]*C))!=0: raise AssertionError("control")
    return {"coefficients":[str(x) for x in coeff],"hjb_identity":str(hjb),
            "clean_rows":clean,"global_max_clean":max(r["max_coefficient"] for r in clean),
            "initial_row_excluded":"tail finite-difference instability at t=0",
            "control":"wrong drift sign changes lambda_0 coefficient and is rejected"}


def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)


def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2499-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2499-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2499-A。P1a 未达成；流体删除的最优性被归约为沿已知轨迹的 HJB 系数不等式 $\lambda_k+kC\le1$，且在最频度 $J$ 取等号。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2499-A：一般控制 ODE 为 $\dot\mu_k=-u_k-(\bar J/D)G_k$，$D=S-2\mu_2$；成本率 1。$c=3$ 轨迹的干净采样点满足系数上界且最大值在 $J$，但解析证明尚未完成。
object=已证／已否：R2498-A 张量积极限；R2497-A 同度序列率级分离；R2496-A 加权 θ 界；R2495-A 自由边界树消息 no-go。
object=下一动作：① 证明或否证流体 HJB 系数不等式；若成立，$u_\infty$ 是全体流体删除规则的最优值，必须转向非流体构造；② 直接证明 $c=3$ 约化图 LP 极限；③ 引入环修正／全局边界条件。
object=禁止把干净采样当作全轨迹证明；禁止把随机度偏删除的有限筛查当作率级最优性；禁止把流体最优性当作 $K/n$ 最优性。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2499-A]
object=流体删除控制的 HJB 最优性判据与 $c=3$ 轨迹筛查；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=核心度分布 $\mu_k(t)$，控制 $u_k\ge0$、$\sum_ku_k=1$，$\bar J=\sum_kku_k$，$S=\sum_kk\mu_k$，$D=S-2\mu_2$，$G_k=k\mu_k-(k+1)\mu_{k+1}$。
exact=(i) 控制 ODE（PROVED-等价）：$\dot\mu_k=-u_k-(\bar J/D)G_k$，删除成本率为 1；最高度规则对应 $u_k=\delta_{kJ}$。
exact=(ii) HJB 系数（PROVED-等价）：令 $V$ 为剩余成本、$\lambda_k=\partial V/\partial\mu_k$、$C=(\sum_k\lambda_kG_k)/D$。Hamilton 函数为 $H(u)=1-\sum_ku_k\lambda_k-\bar JC$，故 $u_k$ 的系数为 $-(\lambda_k+kC)$。
exact=(iii) 最优性判据（PROOF_CANDIDATE）：若沿最高度轨迹对所有 $k\le J$ 有 $\lambda_k+kC\le1$，且在 $k=J$ 取等号，则最高度规则是全体流体控制的最优解；反之若某系数大于 1，则存在改进控制方向。
exact=(iv) 数值筛查（COMPUTATIONALLY_VERIFIED）：$c=3$、$K=30$、步长 $10^{-4}$ 的轨迹上，$t>0.005$ 的采样点均满足最大值在 $J$、系数不超过 $1.001$、HJB 等号残差不超过 $0.001$；$t=0$ 的极小尾部 mass 有限差分不稳定，未计入证书。
exact=(v) 构造筛查（COMPUTATIONALLY_VERIFIED）：加回与随机度偏删除在 $n=1000,2000$ 未改进最高度规则；这不是率级证明。
residual=尚缺沿全轨迹（含初始尾部与度类切换）的解析或区间证明；尚缺从流体最优性到 $K/n$ 构造的近最优性定理；P1a 窗口未变。
gate=research/r2499/finalize_r2499.py；research/r2499/fluid_optimality_probe.py；research/r2499/degree_biased_probe.py；research/r2499/addback_probe.py；decycling_results/finiten/r2499_fluid_optimality_probe.json；decycling_results/finiten/r2499_degree_biased_probe.json；decycling_results/finiten/r2499_addback_probe.json；decycling_results/finiten/r2499_gate.json；sympy Hamilton 系数、干净采样 control、错漂移符号 control。
relation=把“最高度流体是否最优”变成可逐点检查的系数不等式；若证成，则排除全部流体删除改进，若否证则直接给出新构造方向。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-118（R2499-A）：最高度流体最优性等价于沿轨迹的 HJB 系数不等式；干净数值采样支持但未证明。若证成，$u_\infty$ 为全体流体控制最优，P1a 改进必须来自非流体构造。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq=r'exact=队首（R2498 更新）：① 建立自由端口块计数／税（GAP-111）；② 寻找分数独立数工具的直接 ER 实例化，或回到 $c=3$ 约化图 LP 极限与环修正／全局证书（GAP-113／GAP-114／GAP-116／GAP-117）；③ 将级归约与块间隙定理推广至 $c\ge c_3$；④ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq=r'exact=队首（R2499 更新）：① 证明或否证流体 HJB 系数不等式（GAP-118）；② 建立自由端口块计数／税（GAP-111）；③ 直接证明 $c=3$ 约化图 LP 极限并引入环修正／全局证书（GAP-113／GAP-114／GAP-116）；④ 将级归约与块间隙定理推广至 $c\ge c_3$；⑤ $\theta_{RS}$ 真值性或 E′ 局部稳定；⑥ $(L)$ 独立熵弧；⑦ 桶级 $\tau$、串约化核与 GAP-4／GAP-2；⑧ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2499-A 审稿（PROOF_CANDIDATE）：档次为一般最优控制归约加有限数值筛查；强项是把流体最优性化为显式 Hamilton 系数，且干净采样支持最高度规则。硬伤一是全轨迹解析证明缺失；硬伤二是初始尾部有限差分不稳定；硬伤三是流体最优性不等于 $K/n$ 最优性。升档路径为全轨迹区间证书或解析单调性引理；若系数反例出现，则直接导出更优流体控制。未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2499" in line or "GAP-118" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2499"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2499-A 脚本（2026-12-11；流体 HJB 最优性判据）

- r2499/fluid_optimality_probe.py — 最高度流体轨迹的有限差分值梯度与 Hamilton 系数筛查。
- r2499/degree_biased_probe.py — 随机度偏删除筛查。
- r2499/addback_probe.py — 删除后加回筛查。
- r2499/finalize_r2499.py — sympy Hamilton 系数、干净采样 control、原子文档更新与总检。
- JSON decycling_results/finiten/r2499_fluid_optimality_probe.json、r2499_degree_biased_probe.json、r2499_addback_probe.json、r2499_gate.json。
- 口径：HJB 系数全轨迹证明尚未完成；流体最优性不等于 K/n 最优性。
"""
    if "### R2499-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2499_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
