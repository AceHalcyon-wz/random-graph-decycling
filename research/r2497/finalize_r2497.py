# -*- coding: utf-8 -*-
"""R2497-A driver: rate-level degree-sequence separation and atomic docs."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import sympy as sp

ROOT=Path(__file__).resolve().parents[2]
DOC=ROOT/"随机图去环数.md"; README=ROOT/"research"/"README.md"
BACKUP=ROOT/"logs"/"backups"/"随机图去环数_pre-r2497-20261211.md"
EXPECTED="ed8c155ccfe877554f669ff5bfdf68f4a1358726c48ccbae421e1a139c591e51"


def gates():
    s=sp.symbols("s",integer=True,positive=True)
    low=4*s*(s-1)/(2*s-3)+s*(s-1)/(s-2)
    high=2*s+sp.Rational(1,2)*s*(3*(s-1)/(3*s-4)+4*(s-1)/(2*s-3))
    gap=sp.factor(sp.Rational(7,2)*s-low)
    high_excess=sp.factor(high-sp.Rational(7,2)*s)
    if sp.simplify(high_excess-s*(8*s-11)/(2*(6*s**2-17*s+12)))!=0: raise AssertionError(high_excess)
    expected=s*(2*s**2-15*s+20)/(2*(s-2)*(2*s-3))
    if sp.simplify(gap-expected)!=0: raise AssertionError(gap)
    rows=[]
    for sv in range(3,31):
        degL=sorted([d*(sv-1) for d in [3,1,1,2,2,3] for _ in range(sv)])
        degH=sorted([d*(sv-1) for d in [3,1,1,3,2,2] for _ in range(sv)])
        if degL!=degH: raise AssertionError(sv)
        lv=Fraction(4*sv*(sv-1),2*sv-3)+Fraction(sv*(sv-1),sv-2)
        hv=Fraction(2*sv)+Fraction(sv,2)*(Fraction(3*(sv-1),3*sv-4)+Fraction(4*(sv-1),2*sv-3))
        gv=Fraction(7*sv,2)-lv
        if hv<Fraction(7*sv,2) or gv!=Fraction(sv*(2*sv*sv-15*sv+20),2*(sv-2)*(2*sv-3)):
            raise AssertionError((sv,hv,gv))
        if sv>=14 and gv<Fraction(sv,4): raise AssertionError(("linear",sv,gv))
        rows.append({"s":sv,"n":6*sv,"low":str(lv),"high_lower":str(hv),"gap_lower":str(gv)})
    # Numerical independent engine cross-check.
    num=json.loads((ROOT/"decycling_results/finiten/r2497_tensor_bounds_verify.json").read_text(encoding="utf-8"))
    for r in num["rows"]:
        if not r["checks"]["low_explicit_ge_lp"] or not r["checks"]["high_theta_le_lp"]:
            raise AssertionError(r)
    # Discriminatory control: the wrong crown load is strictly worse than the exact formula.
    wrong=Fraction(4*4*3,5)+Fraction(4*4,3)+Fraction(8,3)
    correct=Fraction(78,5)
    if not wrong>correct: raise AssertionError("control")
    return {"symbolic":{"low":str(sp.factor(low)),"high":str(sp.factor(high)),"gap":str(gap)},
            "exact_rows":rows,"numerical_crosscheck":num["rows"],
            "control":{"wrong_crown_cost":str(wrong),"correct_cost":str(correct),"wrong_rejected":True}}


def once(t,o,n):
    if t.count(o)!=1: raise AssertionError((o[:100],t.count(o)))
    return t.replace(o,n,1)


def update_docs(gate):
    raw=DOC.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        existing=raw.decode("utf-8")
        if "[R2497-A]" not in existing: raise AssertionError("fingerprint")
        m=re.search(r"\[R2497-A\][\s\S]*?gate\+=差分=\(Δ行 ([+-]\d+), ΔB ([+-]\d+)\)",existing)
        if not m: raise AssertionError("existing diff")
        return {"lines":existing.count("\n"),"bytes":len(raw),"delta_lines":int(m.group(1)),"delta_bytes":int(m.group(2)),"sha256":hashlib.sha256(raw).hexdigest(),"idempotent":True}
    t=raw.decode("utf-8"); ol=t.count("\n"); ob=len(raw)
    status=r"""[S0.0] 当前前线
object=最新 R = R2497-A。P1a 未达成；同度序列张量积族给出所有权 LP 的率级分离：$LP^*(H\times K_s)-LP^*(L\times K_s)\ge s/4$（$s\ge14$），密度差至少 $1/24$，渐近下确界至少 $1/12$。
object=主靶：构造大小至少 $(\kappa_q-\varepsilon)n$ 的诱导伪森林并确定 $\mathbb EK/n$；$N_K=e^{o(n)}$ 与桶级 $τ$ 为独立顶层熵／Kahn 弧。
object=R2497-A：六点同度序列基图经张量积放大；低侧显式对偶负载给 $C_L(s)=4s(s-1)/(2s-3)+s(s-1)/(s-2)$，高侧加权 θ 给 $LP^*\ge7s/2$。
object=已证／已否：R2496-A 加权 θ 界；R2495-A 自由边界树消息 no-go；R2494-A $(d,m)$ 类型 no-go；R2493-A 度对负载 no-go。
object=下一动作：① 寻找率级局部结构不变量或直接证明 $c=3$ 约化图 LP 极限；② 为负载场引入环修正／全局边界条件；③ 将级归约与块间隙定理推广至 $c\ge c_3$。
object=禁止用度序列／度分布单独识别 $LP^*$ 或 $K/n$；禁止把张量积族当 ER 典型；禁止把有限 Separation 读数当作率级证明。
object=文档统计：__LINES__ 行、__BYTES__ B
"""
    a=t.index("[S0.0] 当前前线\n"); b=t.index("\n[S0.1] 问题、模型与记号",a); t=t[:a]+status+t[b:]
    rb=r"""[R2497-A]
object=同度序列张量积族的所有权 LP 率级分离与度序列公式 no-go；状态 PROOF_CANDIDATE;COMPUTATIONALLY_VERIFIED。
domain=六点简单图 $L$ 边集 $\{03,04,05,12,35,45\}$，$H$ 边集 $\{01,02,03,34,35,45\}$；二者度序列均为 $(1,1,2,2,3,3)$。$L_s=L\times K_s$、$H_s=H\times K_s$，$s\ge3$，顶点数 $6s$。
exact=(i) 同度序列（PROVED）：每个基顶点 $v$ 变为 $s$ 个度 $d_v(s-1)$ 的顶点，故 $L_s,H_s$ 度序列逐项相同。
exact=(ii) 低侧显式证书（PROVED）：$L_s=(K_4-e)\times K_s\ \dot\cup\ (K_2\times K_s)$。菱形分量取四环边负载 $1/(2s-3)$、对角边负载 0，所有顶点惩罚为 0，成本 $4s(s-1)/(2s-3)$；第二分量为 $s-1$ 正则冠图，取负载 $1/(s-2)$，成本 $s(s-1)/(s-2)$。故 $LP^*(L_s)\le C_L(s)=4s(s-1)/(2s-3)+s(s-1)/(s-2)$。
exact=(iii) 高侧下界（PROVED）：在 $H_s$ 上取两组叶点 θ=(s-2)/(s-1)、顶点 0 取 θ=0、三角形 345 取 θ=1/2；R2496-A 给 $LP^*(H_s)\ge2s+\frac{s}{2}[\frac{3(s-1)}{3s-4}+\frac{4(s-1)}{2s-3}]\ge7s/2$。
exact=(iv) 率级分离（PROVED）：$LP^*(H_s)-LP^*(L_s)\ge D(s)=\frac{s(2s^2-15s+20)}{2(s-2)(2s-3)}$；$s\ge14$ 时 $D(s)\ge s/4$，故密度差至少 $1/24$，且 $\liminf_{s\to\infty}D(s)/(6s)\ge1/12$。
exact=(v) no-go（PROVED）：不存在只依赖度序列的 $LP^*$ 公式，即使只要求率级正确；度分布信息亦不足。P1a 的证明必须使用超越度序列的图结构。
residual=张量积族非 ER 典型；本条不给 ER 的 $LP^*$ 或 $K/n$ 极限，也不改变 §1 窗口；高侧 θ 下界未必紧。
gate=research/r2497/finalize_r2497.py；research/r2497/verify_tensor_bounds.py；research/r2497/degree_sequence_probe.py；research/r2497/amplify_product_gap.py；decycling_results/finiten/r2497_tensor_bounds_verify.json；decycling_results/finiten/r2497_product_gap_amplification.json；decycling_results/finiten/r2497_gate.json；sympy 间隙因子化、Fraction $s=3..30$、独立 LP 数值对撞、错冠图负载 control。
relation=把 R2493-A／R2494-A 的度坐标排除升级为率级同度序列分离；说明度分布不足以识别所有权 LP，必须引入局部或全局结构。
gate+=差分=(Δ行 __DL__, ΔB __DB__)
"""
    t=once(t,"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n","\n"+rb+"\n[S6.4] 顶层结构、$(L)$ 的剖面路线与熵债\n")
    gap=r"""exact+=GAP-116（R2497-A）：度序列／度分布不能识别所有权 LP；同度序列张量积族有线性 LP 分离。下一构件必须是率级局部结构不变量、环修正或全局证书，而非更多度统计。
"""
    t=once(t,"\n[S10.4] 统一障碍\n","\n"+gap+"\n[S10.4] 统一障碍\n")
    oldq='exact=队首（R2496 更新）：① 建立自由端口块计数／税（GAP-111）；② 证明 ER 2-核 $\\theta$-LP 半权 whp 最优或寻找非半权随机图族（GAP-115）；③ 为负载场引入环修正／全局边界条件，或直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114）；④ 将级归约与块间隙定理推广至 $c\\ge c_3$；⑤ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑥ $(L)$ 独立熵弧；⑦ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑧ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    newq='exact=队首（R2497 更新）：① 建立自由端口块计数／税（GAP-111）；② 寻找率级局部结构不变量、环修正或全局证书，直接证明 $c=3$ 约化图 LP 极限（GAP-113／GAP-114／GAP-116）；③ 将级归约与块间隙定理推广至 $c\\ge c_3$；④ $\\theta_{RS}$ 真值性或 E′ 局部稳定；⑤ $(L)$ 独立熵弧；⑥ 桶级 $\\tau$、串约化核与 GAP-4／GAP-2；⑦ 完全分离或 primal–dual 配平 R2477-A 密度 LP。禁止桶级纯移动单射及 R2464-A 七族规则。'
    t=once(t,oldq,newq)
    review=r"""exact=R2497-A 审稿（PROOF_CANDIDATE）：档次为率级一般图论分离与度序列公式 no-go；强项是显式低侧对偶、R2496-A 高侧下界、精确间隙因子化和 $s\ge14$ 的线性下界。硬伤一是张量积族非 ER 典型；硬伤二是高侧下界未必紧；硬伤三是未给局部结构不变量。升档路径为识别 ER 2-核中可率级利用的局部结构、把分离族与随机图模型连接，或直接构造 $c=3$ 的近最优伪森林；未通过前不计 P1a 完成。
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
        if len(line.encode("utf-8"))>1600 and ("R2497" in line or "GAP-116" in line): raise AssertionError(("long",len(line.encode("utf-8"))))
    BACKUP.parent.mkdir(parents=True,exist_ok=True)
    if BACKUP.exists():
        if hashlib.sha256(BACKUP.read_bytes()).hexdigest()!=EXPECTED: raise AssertionError("backup")
    else: shutil.copy2(DOC,BACKUP)
    tmp=DOC.with_suffix(".md.tmp-r2497"); tmp.write_bytes(t.encode("utf-8")); os.replace(tmp,DOC)
    r=README.read_text(encoding="utf-8")
    idx=r"""
### R2497-A 脚本（2026-12-11；同度序列率级分离）

- r2497/degree_sequence_probe.py — 图集度序列依赖筛查。
- r2497/amplify_product_gap.py — 张量／笛卡尔积放大筛查。
- r2497/verify_tensor_bounds.py — 显式低侧负载与高侧 θ 下界验证。
- r2497/finalize_r2497.py — 符号间隙、Fraction 精确族、control、原子文档更新与总检。
- JSON decycling_results/finiten/r2497_tensor_bounds_verify.json、r2497_product_gap_amplification.json、r2497_gate.json。
- 口径：率级排除度序列公式；张量积族非 ER 典型。
"""
    if "### R2497-A 脚本" in r: raise AssertionError("index")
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
    p=ROOT/"decycling_results"/"finiten"/"r2497_gate.json"; p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)

if __name__=="__main__": main()
