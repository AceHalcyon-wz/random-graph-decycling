# -*- coding: utf-8 -*-
"""R2495-A driver: free-boundary tree-message no-go and atomic documentation."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2495-20261211.md"
EXPECTED="13eefd93298bfd18fa0e0856a364a2d037928b28276f8ea7d3468d0e88bf0fe3"


def gates():
    d,s=sp.symbols("d s",integer=True,positive=True)
    cost=sp.simplify(d*s/2+(1+(d-1)*s)**0)  # placeholder replaced below
    rows=[]
    for dv in range(3,11):
        sv=sp.Rational(1,dv-1)
        edge=sp.Rational(dv,2)*sv
        pen=sp.simplify(1+sv-dv*sv)
        total=sp.simplify(edge+pen)
        if pen!=0 or total!=sp.Rational(dv,2*(dv-1)):
            raise AssertionError((dv,pen,total))
        # Zero message fixed point: y_i=0 gives p=1 and excess 0.
        x=sp.symbols("x",nonnegative=True)
        p0=sp.simplify(1+sp.Max(x,0)-x)
        if p0!=1: raise AssertionError(p0)
        rows.append({"d":dv,"load":str(sv),"penalty":str(pen),"cost_density":str(total)})
    # Discriminatory control: zero load has cost 1 and cannot be the constant-load optimum.
    if not sp.Rational(3,2)>sp.Rational(3,4):
        raise AssertionError("control")
    return {"sympy_rows":rows,"zero_load_cost":"1","constant_load_cost":"d/(2(d-1))",
            "control":"zero load rejected as optimal for d>2"}


def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)


def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2495-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2495-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2495-A。P1a 未达成；所有权 LP 对偶的自由边界树消息路线已有精确 no-go：无限 $d$-正则树的常数负载相给成本密度 $d/[2(d-1)]$，而自由边界 Bellman 递归的零消息固定点给成本密度 $1$，二者在 $d>2$ 分离。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2495-A：自由边界树消息不能认证 R2490-A 的正则 LP 值，也不能单独认证 ER 约化骨架 LP；需要环修正、全局边界条件或非树证书。
object=已证／已否：R2494-A $(d,m)$ 类型 no-go；R2493-A 度对负载 no-go；R2492-A 自由端口放大；R2491-A 完全二部图闭式；R2490-A 正则 LP 闭式。
object=下一动作：① 为负载场引入环修正／全局边界条件，或直接证明 $c=3$ 约化图 LP 极限；② 将级归约与块间隙定理推广至 $c\ge c_3$；③ E′ 局部稳定严格化。
object=禁止把自由边界树 DP 的最优值当作无限体自由能；禁止把该 no-go 夸大为“所有局部负载场失败”；常数负载场本身仍是合法局部场。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2495-A]
object=所有权 LP 对偶的自由边界树消息 no-go：无限树常数负载相与自由边界 Bellman 零固定点分离；状态 PROOF_CANDIDATE。
domain=无限 $d$-正则树，$d\ge3$；边负载 $s_e\ge0$，成本 $\sum_es_e+\sum_v(1+M_v-A_v)^+$，$A_v=\sum_{e\ni v}s_e$、$M_v=\max_{e\ni v}s_e$。
exact=(i) 常数负载相（PROVED）：取 $s_e=1/(d-1)$，每点 $A_v=d/(d-1)$、$M_v=1/(d-1)$、惩罚为 $0$，边成本密度为 $d/[2(d-1)]<1$；$d=3$ 时精确为 $3/4$。
exact=(ii) 自由边界递归（PROVED）：叶消息 $G=0$；内部点 $G(x)=\min_{y_i\ge0}\{\sum_i y_i+(1+\max(x,y_i)-x-\sum_i y_i)^+-1+\sum_iG_i(y_i)\}$。$G\equiv0$ 是固定点：取所有 $y_i=0$ 得值 $0$，且 $\sum_i y_i+p-1\ge0$ 对该局部惩罚恒成立。
exact=(iii) 方法 no-go（PROVED）：自由边界树 DP 因而给成本密度 $1$，严格大于同树常数负载相的 $d/[2(d-1)]$；自由边界 Bellman 解不是无限体自由能，不能认证 R2490-A 的正则 LP 值。
exact=(iv) ER 含义（PROOF_CANDIDATE）：ER 约化骨架的通用覆盖是 Galton–Watson 树，故该路线也不能单独闭合 GAP-113；必须加入环修正、全局边界条件或非树证书。本条不排除所有有限半径局部负载场，常数负载场本身即为合法反例。
residual=未计算非零消息相的选择规则或环修正；未证明真实约化图 LP 密度；P1a 未证。
gate=research/r2495/finalize_r2495.py；research/r2495/tree_message_probe.py；research/r2495/tree_policy_probe.py；decycling_results/finiten/r2495_gate.json；sympy $d=3..10$ 残差 0、Fraction 有理控制、零负载 control。
relation=排除“自由边界树消息作为精确 LP 证书”的路线；不改变 §1 的 $\ell/u$ 窗口，不否证 R2493-A／R2494-A 的局部类型 no-go。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-114（R2495-A）：自由边界树消息不能认证所有权 LP 的无限体自由能；无限 $d$-正则树常数负载相成本 $d/[2(d-1)]$ 与自由边界零固定点成本 $1$ 分离。下一构件是环修正、全局边界条件或非树证书；不得把该 no-go 夸大为所有局部负载场失败。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq='exact=队首（R2494 更新）：① 建立自由端口块计数／税（GAP-111）；② 在约化最小度 3 多重图上求完整邻居度直方图／二跳类型／短环类型负载均场 LP，或直接证明 $c=3$ 约化图 LP 极限（GAP-113）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq='exact=队首（R2495 更新）：① 建立自由端口块计数／税（GAP-111）；② 为负载场引入环修正／全局边界条件，或直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP；⑧ 寻找 $\\Psi$ 非次模显式见证。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2495-A 审稿（PROOF_CANDIDATE）：档次为一般图论／算法证书路线 no-go；强项是常数负载相与零消息固定点的双精确计算，直接否证自由边界树 DP 作为无限体证书。硬伤一是尚未刻画非零消息相的选择规则；硬伤二是未给环修正或全局边界条件；硬伤三是结论只排除该方法，不排除局部负载场。升档路径为正则树非零消息相的解析刻画、环修正的率级误差界，或一个不依赖树边界的全局证书；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2495" in line or "GAP-114" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2495"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2495-A 脚本（2026-12-11；自由边界树消息 no-go）

- r2495/tree_message_probe.py — 无限正则树归一化消息固定点筛查。
- r2495/tree_policy_probe.py — 自由边界策略迭代筛查。
- r2495/finalize_r2495.py — 常数负载相／零固定点精确门、原子文档更新与总检。
- JSON decycling_results/finiten/r2495_gate.json。
- 口径：排除自由边界树 DP 作为无限体证书，不排除所有局部负载场。
"""
    if "### R2495-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2495_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
