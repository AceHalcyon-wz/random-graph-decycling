"""R1048：诱导森林/伪森林计数的**精确全谱机器**（子集格 zeta 变换）+ 接触判据实验。

引理 R1048-A（本脚本核验；F16 / R61-C 的计数形态）
  对 A ⊆ V：
    A 是**伪森林** ⟺ max_{B⊆A}(e(B) - |B|) <= 0        （max 在空集取 0）
    A 是**森林**   ⟺ max_{∅≠B⊆A}(e(B) - |B| + 1) <= 0
  理由：pseudoforest ⟺ 每个连通分量 e<=v；而 max_{B⊆A}(e(B)-|B|) 在某个分量上取到。
  ⟹ 两个"集合函数"都是 g(B) 的 **max-plus zeta 变换**（子集格上的 max 卷积），
     而 e(B) 本身是 0/1 边指示的 **sum zeta 变换**。故整张表 O(n·2^n) 内存/时间。

用途（直击 (U)/(L) 的规范对象）
  N_k = # 大小 k 的诱导伪森林 ⟹ H_q^{(n)}(k/n) := (1/n) log N_k 是 H_q(κ) 的有限 n 面；
  检验规范形态的两个断言：① **接触** H_q(κ_q-ε)=0；② 不等式 H_q(κ) <= β*(κ_q-κ)。
  副产品：E0 = n - max{k : N_k^pf > 0}、φ = n - max{k : N_k^f > 0}（精确，非 ILP）。

验证门（D-16）：n <= 6 与朴素并查集暴力逐位对照（两种计数 + φ/E0 全同）。
落盘 decycling_results/finiten/pf_entropy_exact_n{n}_c{c}.json
用法：python research/finiten/pf_entropy_exact.py c=3 ns=14,16,18,20,22 seeds=2
"""
import sys, json, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out
from research.finiten.lp_load_field import sample_er

TH = {3.0: 0.13480, 4.0: 0.21289}


# ---------------- 引理 R1048-A 的机器 ----------------
def zeta_sum(g, n):
    """sum zeta：g[B] <- sum_{S⊆B} g[S]（原位，视图无拷贝）。
    方向：bit 置位的半边**接收** bit 清零的半边（子集和）；反向则得超集和（R1048 验证门抓到过）。"""
    for i in range(n):
        gv = g.reshape((1 << (n - 1 - i)), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    return g


def zeta_max(g, n):
    """max zeta：g[B] <- max_{S⊆B} g[S]（方向同 zeta_sum）。"""
    for i in range(n):
        gv = g.reshape((1 << (n - 1 - i)), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    return g


def full_counts(n, u, v):
    N = 1 << n
    eB = np.zeros(N, dtype=np.float32)
    for a, b in zip(u.tolist(), v.tolist()):
        eB[(1 << a) | (1 << b)] += 1.0
    zeta_sum(eB, n)                               # eB[B] = e(B)
    pc = np.bitwise_count(np.arange(N, dtype=np.uint32)).astype(np.float32)
    # 伪森林：psi = max_{B⊆A}(e(B)-|B|)；A 可行 <=> psi<=0
    psi = zeta_max(eB - pc, n)
    okpf = psi <= 0.0
    # 森林：psi_f = max_{∅≠B⊆A}(e(B)-|B|+1)
    gf = eB - pc + 1.0
    gf[0] = -1e9
    psif = zeta_max(gf, n)
    okf = (np.arange(N) == 0) | (psif <= 0.0)
    kk = pc.astype(np.int64)
    Npf = np.bincount(kk[okpf], minlength=n + 1).astype(np.int64)
    Nf = np.bincount(kk[okf], minlength=n + 1).astype(np.int64)
    return Npf, Nf


# ---------------- 验证门：暴力并查集 ----------------
def brute_counts(n, u, v):
    import itertools
    Npf = np.zeros(n + 1, np.int64); Nf = np.zeros(n + 1, np.int64)
    for mask in range(1 << n):
        A = [i for i in range(n) if (mask >> i) & 1]
        par = {i: i for i in A}
        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        e_in = 0
        ec = {}
        vc = {i: 1 for i in A}
        for a, b in zip(u.tolist(), v.tolist()):
            if ((mask >> a) & 1) and ((mask >> b) & 1):
                e_in += 1
                ra, rb = f(a), f(b)
                ec[ra] = ec.get(ra, 0) + 1
                if ra != rb:
                    par[ra] = rb
                    ec[rb] = ec.get(rb, 0) + ec.pop(ra, 0)
                    vc[rb] = vc.get(rb, 0) + vc.pop(ra, 0)
        k = len(A)
        # D-81 FIX (2026-09-15): pf <=> PER-COMPONENT e_i <= v_i.
        # The old test "total cyclomatic <= 1" is WRONG (two disjoint triangles give
        # cyclomatic 2 yet are a pseudoforest).  Forest <=> e_in == k - #comps.
        ok_pf = all(ec.get(r, 0) <= vc[r] for r in vc)
        Npf[k] += 1 if ok_pf else 0
        Nf[k] += 1 if e_in == k - len(vc) else 0
    return Npf, Nf


def main():
    a = dict(x.split("=") for x in sys.argv[1:]) if len(sys.argv) > 1 else {}
    cs = [float(x) for x in a.get("c", "3").split(",")]
    ns = [int(x) for x in a.get("ns", "14,16,18,20").split(",")]
    seeds = int(a.get("seeds", "2"))
    t0 = time.time()
    for c in cs:
        for n in ns:
            for sd in range(seeds):
                u, v = sample_er(n, c, 991 * n + 7 * sd + int(10 * c))
                Npf, Nf = full_counts(n, u, v)
                node = dict(c=c, n=n, seed=sd, m=int(u.size),
                            Npf=Npf.tolist(), Nf=Nf.tolist(),
                            E0=n - int(np.max(np.where(Npf > 0)[0])),
                            phi=n - int(np.max(np.where(Nf > 0)[0])))
                if n <= 6:
                    bp, bf = brute_counts(n, u, v)
                    node["gate_ok"] = bool(np.array_equal(bp, Npf) and np.array_equal(bf, Nf))
                    print(f"  GATE n={n} ok={node['gate_ok']}", flush=True)
                node["theta"] = TH.get(c)
                node["kappa_q"] = 1 - TH.get(c, float("nan"))
                # 速率面
                with np.errstate(divide="ignore"):
                    node["rate_pf"] = [float(np.log(x) / n) if x > 0 else None for x in Npf]
                    node["rate_f"] = [float(np.log(x) / n) if x > 0 else None for x in Nf]
                node["secs"] = time.time() - t0
                fp = out("finiten", f"pf_entropy_exact_n{n}_c{int(10*c)}_{sd}.json")
                Path(fp).write_text(json.dumps(node, ensure_ascii=False), encoding="utf-8")
                kq = node["kappa_q"]
                printable = [(k, int(Npf[k]), round(np.log(Npf[k]) / n, 4) if Npf[k] > 0 else None)
                             for k in range(n + 1)]
                print(f"c={c} n={n} sd={sd} m={u.size} E0={node['E0']} phi={node['phi']} "
                      f"kappa_q={kq:.3f} maxk_pf={int(np.max(np.where(Npf>0)[0]))} "
                      f"maxk_f={int(np.max(np.where(Nf>0)[0]))} t={time.time()-t0:.1f}s", flush=True)
                print("   (k, N_pf, (1/n)logN_pf):", printable, flush=True)


if __name__ == "__main__":
    main()
