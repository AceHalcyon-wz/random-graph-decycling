# -*- coding: utf-8 -*-
"""R2367-A 门：双分次对象 T_G(u,y) 的秩-6 端口代数（2-和精确转移）。

对象：T_G(u,y) = sum_{F 森林} u^{|F|} y^{c(F)} prod_{C in pi(F)} |C|，
      pi(F) 为跨生子图 (V,F) 的分量（含孤立点）。

端口向量：对终端 {s,t}，状态 = (s,t 是否同块, 每块的"已放根"标记)。
  conn=False: 2 块 -> 4 个标记态；conn=True: 1 块 -> 2 个标记态；合计 6。
  phi^{sigma} = sum_{(F, marks)} u^{|F|} y^{c(F)-#blocks} prod_{marked block}|C|
  （闭块已即时取 y 与 |C|；开块延后。）
终值：T_G = sum_{sigma 全标记} y^{#blocks(sigma)} phi^{sigma}。

判别性 control：
  C1 错误合并规则（每合并一次添一个 y）必须失配；
  C2 行列式口径（把未覆盖顶点也记 y，即 y^{n-|F|}）必须失配（单体数非端口局部）。
"""
import json
import os
import sympy as sp

OUT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "decycling_results", "finiten", "r2367_port_algebra.json")


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        self.p[ra] = rb
        return True


def comps(n, edges):
    d = DSU(n)
    for a, b in edges:
        d.union(a, b)
    g = {}
    for v in range(n):
        g.setdefault(d.find(v), set()).add(v)
    return list(g.values())


def forests(n, edges):
    m = len(edges)
    out = []
    for mask in range(1 << m):
        es = [edges[i] for i in range(m) if mask >> i & 1]
        d = DSU(n)
        ok = True
        for a, b in es:
            if not d.union(a, b):
                ok = False
                break
        if ok:
            out.append(es)
    return out


def states():
    out = []
    for conn in (False, True):
        if conn:
            out.append((True, (0,)))
            out.append((True, (1,)))
        else:
            for ms in ((0, 0), (1, 0), (0, 1), (1, 1)):
                out.append((False, ms))
    return out


def phi(n, edges, s, t, u, y, owner=True, det_gauge=False):
    """端口向量。owner=True 时端口终端归本侧（标记因子 |C|）；
    owner=False 时端口终端归对侧（标记因子 |C| - 本块所含端口数）。"""
    res = {st: sp.Integer(0) for st in states()}
    for es in forests(n, edges):
        cs = comps(n, es)
        bs = [c for c in cs if s in c][0]
        bt = [c for c in cs if t in c][0]
        conn = bs == bt
        blocks = [bs] if conn else [bs, bt]
        closed = [c for c in cs if c not in blocks]
        e = len(closed)          # 延后指数 = c - #blocks
        base = u ** len(es) * y ** e
        for c in closed:
            base *= len(c)
        if det_gauge:
            base *= y ** (n - len({v for ed in es for v in ed}))

        def mk(c):
            if owner:
                return len(c)
            return len(c) - len(c & {s, t})

        if conn:
            for f in (0, 1):
                w = base * (mk(bs) if f else 1)
                res[(True, (f,))] += w
        else:
            for ms in ((0, 0), (1, 0), (0, 1), (1, 1)):
                w = base
                if ms[0]:
                    w *= mk(bs)
                if ms[1]:
                    w *= mk(bt)
                res[(False, ms)] += w
    return res


def T_from_phi(ph, y):
    tot = sp.Integer(0)
    for (conn, ms), w in ph.items():
        if all(ms):
            tot += w * y ** (1 if conn else 2)
    return sp.expand(tot)


def T_direct(n, edges, u, y):
    tot = sp.Integer(0)
    for es in forests(n, edges):
        cs = comps(n, es)
        w = u ** len(es) * y ** len(cs)
        for c in cs:
            w *= len(c)
        tot += w
    return sp.expand(tot)


def compose(ph1, ph2, y, bad_rule=False):
    out = {st: sp.Integer(0) for st in states()}
    for (c1, m1), w1 in ph1.items():
        for (c2, m2), w2 in ph2.items():
            if w1 == 0 or w2 == 0:
                continue
            if c1 and c2:                      # 两侧都连通 -> 成圈，非森林
                continue
            if c1 or c2:                       # 恰一侧连通：三块并为一块
                mm = list(m1) + list(m2)
                if sum(mm) > 1:
                    continue
                st = (True, (sum(mm),))
            else:                              # 端口分别配对
                a = m1[0] + m2[0]
                b = m1[1] + m2[1]
                if a > 1 or b > 1:
                    continue
                st = (False, (a, b))
            w = w1 * w2
            if bad_rule:
                w *= y
            out[st] += w
    return {k: sp.expand(v) for k, v in out.items()}


def relabel(e, s, t):
    """把一侧重标到 {s->0, t->1, 内部点->2..}，返回 (n, 新边表)。"""
    inner = sorted({v for ed in e for v in ed} - {s, t})
    mp = {s: 0, t: 1}
    for i, v in enumerate(inner):
        mp[v] = 2 + i
    return 2 + len(inner), [(mp[a], mp[b]) for a, b in e], set(inner)


def run_case(name, e1, e2, s, t):
    u, y = sp.symbols("u y")
    n1, G1, I1 = relabel(e1, s, t)
    n2, G2, I2 = relabel(e2, s, t)
    nG = n1 + n2 - 2
    m1 = {0: 0, 1: 1}
    for i in range(len(I1)):
        m1[2 + i] = 2 + i
    m2 = {0: 0, 1: 1}
    for i in range(len(I2)):
        m2[2 + i] = 2 + len(I1) + i
    GG = [(m1[a], m1[b]) for a, b in G1] + [(m2[a], m2[b]) for a, b in G2]
    ph1 = phi(n1, G1, 0, 1, u, y, owner=True)
    ph2 = phi(n2, G2, 0, 1, u, y, owner=False)
    phg = phi(nG, GG, 0, 1, u, y, owner=True)
    phc = compose(ph1, ph2, y)
    # control A：错误归属（两侧都用 owner 向量）
    phc_own = compose(ph1, phi(n2, G2, 0, 1, u, y, owner=True), y)
    # control B：错误 y 规则（每次合并添一个 y）
    phc_bad = compose(ph1, ph2, y, bad_rule=True)
    # control C：行列式口径（未覆盖顶点记 y），端口代数应不闭合
    phc_det = compose(phi(n1, G1, 0, 1, u, y, True, True),
                      phi(n2, G2, 0, 1, u, y, False, True), y)

    return {
        "name": name,
        "n_glued": nG, "m_glued": len(GG),
        "vec_match": all(sp.expand(phc[k] - phg[k]) == 0 for k in phg),
        "T_match": sp.expand(T_from_phi(phc, y) - T_direct(nG, GG, u, y)) == 0,
        "T_direct": str(T_direct(nG, GG, u, y)),
        "CA_owner_must_fail": any(sp.expand(phc_own[k] - phg[k]) != 0 for k in phg),
        "CB_bad_y_must_fail": any(sp.expand(phc_bad[k] - phg[k]) != 0 for k in phg),
        "CC_det_gauge_must_fail": any(sp.expand(phc_det[k] - phg[k]) != 0 for k in phg),
    }



def lap_det(n, edges, u):
    L = sp.zeros(n, n)
    for a, b in edges:
        L[a, b] -= u
        L[b, a] -= u
        L[a, a] += u
        L[b, b] += u
    return sp.expand((sp.eye(n) + L).det())


def extra_checks():
    u, y = sp.symbols("u y")
    out = {"det_slice": [], "chain3": []}
    # (A) y=1 切片 = det(I+uL)（矩阵—森林定理），逐图
    for nm, n, es in [("P3", 3, [(0, 1), (1, 2)]), ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
                      ("K4", 4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]),
                      ("theta", 4, [(0, 1), (0, 2), (1, 2), (2, 3), (0, 3)])]:
        T1 = sp.expand(T_direct(n, es, u, 1))
        out["det_slice"].append({"name": nm, "match": sp.expand(T1 - lap_det(n, es, u)) == 0,
                                 "T_y1": str(T1), "det": str(lap_det(n, es, u))})
    # (B) 三块链结合作：((B1 +2 B2) +2 B3) 与直接算
    # B1: s-1-t 路径, B2: s-2-t 路径, B3: s-3-t 路径
    b1 = [(0, 2), (2, 1)]
    b2 = [(0, 2), (2, 1)]
    b3 = [(0, 2), (2, 1)]
    ph1 = phi(3, b1, 0, 1, u, y, owner=True)
    ph2 = phi(3, b2, 0, 1, u, y, owner=False)
    ph12 = compose(ph1, ph2, y)
    # 把 ph12 视作 (n=4) 的 owner 向量，与 b3 的非 owner 向量复合
    ph3 = phi(3, b3, 0, 1, u, y, owner=False)
    ph123 = compose(ph12, ph3, y)
    # 直接把三块串成 theta(1,2,2)? 三块并联 = 三条 s-t 路径长 2 => theta(2,2,2)
    es = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]
    direct = T_direct(5, es, u, y)
    out["chain3"].append({"name": "theta222=3xP3", "match": sp.expand(T_from_phi(ph123, y) - direct) == 0,
                          "T": str(direct)})
    return out


def main():
    u, y, lam = sp.symbols("u y lam")
    cases = [
        ("C4=P3+P3", [(0, 1), (1, 2)], [(0, 1), (1, 2)], 0, 2),
        ("theta122=C3+P3", [(0, 2), (0, 1), (1, 2)], [(0, 1), (1, 2)], 0, 2),
        ("par2+P3", [(0, 2), (0, 2)], [(0, 1), (1, 2)], 0, 2),
        ("K4+P3", [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)], [(0, 1), (1, 2)], 0, 2),
        ("C5=par2+P4", [(0, 2)], [(0, 1), (1, 3), (3, 2)], 0, 2),
        ("twoP4=K23? ", [(0, 1), (1, 2), (2, 3)], [(0, 4), (4, 2)], 0, 2),
    ]
    res = {"meta": {"script": "research/r2367/port_algebra.py", "sympy": sp.__version__},
           "cases": []}
    for nm, e1, e2, s, t in cases:
        res["cases"].append(run_case(nm, e1, e2, s, t))
    res["all_vec"] = all(c["vec_match"] for c in res["cases"])
    res["all_T"] = all(c["T_match"] for c in res["cases"])
    res["all_CA"] = all(c["CA_owner_must_fail"] for c in res["cases"])
    res["all_CB"] = all(c["CB_bad_y_must_fail"] for c in res["cases"])
    res["all_CC"] = all(c["CC_det_gauge_must_fail"] for c in res["cases"])
    res["extra"] = extra_checks()

    # 行和恒等式：T 的 y=1 切片 = det(I+uL)（矩阵—森林定理）
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    for c in res["cases"]:
        print("%-16s n=%-2d m=%-2d vec=%-5s T=%-5s CA=%-5s CB=%-5s CC=%-5s  %s"
              % (c["name"], c["n_glued"], c["m_glued"], c["vec_match"], c["T_match"],
                 c["CA_owner_must_fail"], c["CB_bad_y_must_fail"],
                 c["CC_det_gauge_must_fail"], c["T_direct"][:56]))
    for d in res["extra"]["det_slice"]:
        print("y=1 slice %-6s %s" % (d["name"], d["match"]))
    for d in res["extra"]["chain3"]:
        print("chain3 %-14s %s" % (d["name"], d["match"]))
    print("ALL", res["all_vec"], res["all_T"], res["all_CA"], res["all_CB"], res["all_CC"], "->", OUT)


if __name__ == "__main__":
    main()
