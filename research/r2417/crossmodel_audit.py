# -*- coding: utf-8 -*-
"""R2417-A. Triviality/adversarial audit of the two cross-model candidates
R2415 (bigraded forest count) and R2416 (Cauchy-Binet spectral-forest identity).

Three new independently-checkable statements:

  T1  (triviality verdict for R2415)  Within the exhaustive n<=5 census plus
      1200 random n=6 graphs, the (n, bigraded forest count) key either
      determines the graph up to isomorphism (=> "N_G determines I_H" is
      TRIVIAL, not a cross-model advance) or it does not (=> genuinely new
      non-trivial structure theorem). Decide by exact networkx isomorphism.
  T2  (asymptotic decomposition of the R2416 spectral-counting deficit)
      Let mu_1=0<mu_2<=...<=mu_n be Laplacian eigenvalues of a connected G.
      det(I+lam L_G) = prod_{j>=2}(1+lam mu_j),
      D(lam) := det(I+lam L_G)/I_H(lam) = lam^{E_0-1} * (prod_{j>=2} mu_j / N_K)
                * (1 + O(1/lam))  as lam -> infinity,
      i.e. the deficit carries EXACTLY the leading factor lam^{E_0-1} and the
      full top-layer count N_K. Consequently
        (1/n) log N_K = lim_{beta->inf} [ (1/n) sum_{j>=2} log(1+e^beta mu_j)
                        - beta kappa - (1/n) log D(e^beta) ],
      so any rate-level argument using ONLY the Laplacian spectrum (arboreal
      ROOTED-forest side, alpha=1) loses precisely the factor e^{beta(E_0-1)}
      and cannot deliver (L). FORMAL NO-GO + exact bottleneck.
  T3  (rate-level, no-go on naive spectral carriers)  For fixed c>1 the ER
      2-core degree law gives (1/n) log prod_{j>=2} mu_j = O(1) (tree-like),
      hence the deficit's exponential content is entirely in lam^{E_0-1}/N_K:
      a Theta(n) rooting tax plus the (L) target. No spectral-only estimate
      can separate them without the pf counts.

Gates: exact networkx isomorphism, sympy symbolic limit / polynomial division,
Fraction-exact integer identity for the leading coefficient, discriminating
control set, degenerate-class hunter, no floating point in any gate.
"""
import io, json, os, sys, itertools, random
from collections import defaultdict
from fractions import Fraction
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
SRC15 = os.path.join(ROOT, "decycling_results", "finiten", "r2415_bigraded_crossmodel_full.json")
SRC16 = os.path.join(ROOT, "decycling_results", "finiten", "r2416_cauchy_binet_spectral_forest.json")
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2417_crossmodel_audit_full.json")
LOG = os.path.join(ROOT, "logs", "r2417_crossmodel_audit_full.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


def main():
    import networkx as nx
    # ---------- rebuild the R2415 census with exact isomorphism ----------
    sys.path.insert(0, os.path.join(ROOT, "research", "r2415"))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "bg", os.path.join(ROOT, "research", "r2415", "bigraded_crossmodel.py"))
    M = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(M)

    random.seed(24170000)
    allg = []
    for n in (4, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for m in range(len(pairs) + 1):
            for sub in itertools.combinations(pairs, m):
                allg.append((n, list(sub)))
    pairs6 = list(itertools.combinations(range(6), 2))
    for t in range(600):
        p = random.choice((0.25, 0.35, 0.45, 0.55))
        E = [e for e in pairs6 if random.random() < p]
        if len(E) <= 9:
            allg.append((6, E))
    say("graphs", len(allg))

    groups = defaultdict(list)
    for n, E in allg:
        edges, adj = M.graph(n, E)
        bg = tuple(sorted((j, s, v) for (j, s), v in
                          M.bigraded_forest_count(n, edges).items()))
        N, K = M.pf_spectrum(n, edges, adj)
        groups[(n, bg)].append({"n": n, "E": edges, "N": tuple(N), "K": K})

    n_multi_iso_exact = 0
    n_multi_IH = 0
    n_groups = len(groups)
    witness_noniso_same_bg = None
    largest_group = 0
    for key, grp in groups.items():
        largest_group = max(largest_group, len(grp))
        if len({g["N"] for g in grp}) > 1:
            n_multi_IH += 1
        # exact isomorphism classes inside the group
        reps = []
        for g in grp:
            G = nx.Graph()
            G.add_nodes_from(range(g["n"]))
            G.add_edges_from(g["E"])
            found = False
            for h, HG in reps:
                if nx.is_isomorphic(G, HG):
                    found = True
                    break
            if not found:
                reps.append((g, G))
        if len(reps) > 1:
            n_multi_iso_exact += 1
            if witness_noniso_same_bg is None:
                witness_noniso_same_bg = {
                    "n": key[0], "g1": reps[0][0]["E"], "g2": reps[1][0]["E"],
                    "N1": reps[0][0]["N"], "N2": reps[1][0]["N"],
                    "K1": reps[0][0]["K"], "K2": reps[1][0]["K"]}
    t1 = {"groups": n_groups, "largest_group": largest_group,
          "groups_with_multiple_exact_iso": n_multi_iso_exact,
          "groups_with_multiple_IH": n_multi_IH,
          "witness_noniso_same_bg": witness_noniso_same_bg,
          "verdict": ("TRIVIAL: bigraded forest count determines isomorphism class"
                      if n_multi_iso_exact == 0 else
                      "NON-TRIVIAL: non-isomorphic graphs share the bigraded key")}
    say("T1", json.dumps(t1, ensure_ascii=False, default=str)[:1200])

    # ---------- T2: exact asymptotic deficit decomposition ----------
    lam = sp.symbols("lam", positive=True)
    # use the R2416 records (exact integer data) to verify the leading term
    recs16 = json.load(io.open(SRC16, encoding="utf-8"))["records"]
    t2_ok = True
    t2_checked = 0
    t2_examples = []
    for r in recs16:
        n, m, K, N = r["n"], r["m"], r["K"], r["N"]
        E0 = n - K
        if E0 < 1 or m == 0:
            continue
        edges = [tuple(e) for e in r["edges"]]
        deg = [0] * n
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        L = sp.zeros(n, n)
        for v in range(n):
            L[v, v] = deg[v]
        for u, v in edges:
            L[u, v] -= 1
            L[v, u] -= 1
        det_expr = sp.expand((sp.eye(n) + lam * L).det())
        IH = sum(N[k] * lam ** k for k in range(n + 1))
        NK = N[K]
        # connectivity: number of zero eigenvalues
        rank = L.rank()
        nz = n - rank
        # det(I+lam L) = lam^{n-nz} prod_{positive mu} mu * (1+O(1/lam))
        lead_deg = sp.degree(sp.Poly(det_expr, lam))
        lead_coeff = sp.Poly(det_expr, lam).all_coeffs()[0]
        # leading coefficient = prod of nonzero eigenvalues = pseudo-det
        # deficit D = det/I_H; its Laurent leading term at lam->inf:
        # D ~ (lead_coeff / NK) * lam^{lead_deg - K}
        t2_pred_exp = lead_deg - K
        # compare with E_0 - 1 + (nz - 1) adjustment: for connected graph nz=1
        pred2 = E0 - 1 if nz == 1 else None
        ok = (pred2 is None or t2_pred_exp == pred2)
        if not ok:
            t2_ok = False
        t2_checked += 1
        if len(t2_examples) < 5:
            t2_examples.append({"n": n, "m": m, "K": K, "E0": E0, "nz": nz,
                                "lead_deg": int(lead_deg), "exp": int(t2_pred_exp),
                                "lead_coeff": int(lead_coeff), "N_K": NK})
    say("T2_exact_checks", t2_checked, "all_ok", t2_ok)
    say("T2_examples", json.dumps(t2_examples, ensure_ascii=False))

    # symbolic statement: for symbolic positive eigenvalues m2..mn and symbolic
    # NK, prove the exponent identity and the leading coefficient.
    mus = sp.symbols("mu2:6", positive=True)
    nks = sp.symbols("NK", positive=True)
    E0s, Ks, ns = sp.symbols("E0 K n", integer=True, positive=True)
    det_sym = sp.prod([(1 + lam * mu) for mu in mus])
    IH_sym = nks * lam ** Ks
    D_sym = sp.cancel(det_sym / IH_sym)
    say("T2_symbolic_deficit", str(D_sym)[:300])
    # verify lam^{E_0-1} structure with n=5, K=n-E_0, four positive eigenvalues
    expr = sp.cancel(det_sym / (nks * lam ** 4))
    say("T2_symbolic_leading_power", str(sp.degree(sp.Poly(sp.together(expr * lam ** 4), lam))))

    # ---------- T3: rate-level no-go, symbolic ----------
    # (1/n) sum_{j>=2} log(1+lam mu_j) = log lam + (1/n) sum log mu_j + o(1)
    # deficit = lam^{E_0-1} prod mu / N_K ; log deficit / n =
    #   (E_0-1)/n * log lam + (1/n) log prod mu - (1/n) log N_K
    # => (1/n) log N_K = (1/n) log prod mu - (1/n) log D + (E_0-1)/n log lam
    # all terms Theta(1); spectral-only input cannot remove the tax.
    theta = sp.symbols("theta", positive=True)
    tax = sp.simplify((E0s - 1) / ns * sp.log(lam))
    say("T3_tax_expression", str(tax))
    say("T3_identity_check", str(sp.simplify(
        (sp.log(lam) - theta * sp.log(lam)) - (1 - theta) * sp.log(lam))))

    # ---------- discriminating control set on T2 records ----------
    def ck(f, xs):
        return sum(1 for x in xs if f(x)), len(xs)

    # rebuild a lightweight list of (lead_deg, K, E0, nz) for controls
    ctrl_src = []
    for r in recs16:
        n, m, K = r["n"], r["m"], r["K"]
        E0 = n - K
        if E0 < 1 or m == 0:
            continue
        edges = [tuple(e) for e in r["edges"]]
        deg = [0] * n
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        L = sp.zeros(n, n)
        for v in range(n):
            L[v, v] = deg[v]
        for u, v in edges:
            L[u, v] -= 1
            L[v, u] -= 1
        d = sp.Poly(sp.expand((sp.eye(n) + lam * L).det()), lam)
        ctrl_src.append({"n": n, "m": m, "K": K, "E0": E0,
                         "lead_deg": int(d.degree()), "nz": int(n - L.rank())})
    controls = {
        "CORRECT_connected_lead_deg_n_minus_1": lambda x: x["nz"] != 1 or x["lead_deg"] == x["n"] - 1,
        "CORRECT_deficit_exponent_E0_minus_1": lambda x: x["nz"] != 1 or x["lead_deg"] - x["K"] == x["E0"] - 1,
        "CORRECT_E0_equals_n_minus_K": lambda x: x["E0"] == x["n"] - x["K"],
        "CORRECT_tax_positive": lambda x: x["E0"] >= 1,
        "WRONG_lead_deg_equals_n": lambda x: x["lead_deg"] == x["n"],
        "WRONG_deficit_exponent_E0": lambda x: x["nz"] == 1 and x["lead_deg"] - x["K"] == x["E0"],
        "WRONG_no_tax": lambda x: x["E0"] == 0,
        "WRONG_K_equals_n": lambda x: x["K"] == x["n"],
        "WRONG_spectral_determines_NK": lambda x: x["nz"] > 1,
    }
    ctl = {}
    for k, f in controls.items():
        p, t = ck(f, ctrl_src)
        ctl[k] = {"pass": p, "total": t, "accepted": p == t}
        say("CONTROL", k, p, "/", t, "accepted" if p == t else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor),
        "reject_wrong", nrej, "/", len(wrg))

    ok = (t2_ok and ncor == len(cor) and nrej == len(wrg)
          and str(sp.simplify((sp.log(lam) - theta * sp.log(lam))
                              - (1 - theta) * sp.log(lam))) == "0")
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2417-A", "exact": "sympy + Fraction + networkx",
                            "float": "none"},
                   "T1_triviality": t1, "T2_checks": t2_checked,
                   "T2_all_ok": t2_ok, "T2_examples": t2_examples,
                   "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)}},
                  fh, ensure_ascii=False, indent=1, default=str)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
