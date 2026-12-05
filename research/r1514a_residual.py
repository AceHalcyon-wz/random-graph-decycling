# -*- coding: utf-8 -*-
"""R1514-A: (CS) 残余类（非终端最小度>=3、终端两两不邻）大域扫描。

残余类来自 R1513 归约：若 (CS) 有反例，取边数最小者 U（S>0 且 m 最小），则
  (R1) 非终端顶点度数 >= 3；
  (R2) 无终端-终端边（ga/gb 边 => S=0；ab 边 => S=-c_SS-2c_SP<=0）。
本脚本在残余类内枚举/随机搜索 S>0。找到 => (CS) 假；全 <=0 => 支持 (CS)。
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from r1510c_engine import pi_dp, eval_all_triples  # noqa: E402


def rand_regular(n, d, rng, tries=500):
    if n * d % 2:
        return None
    for _ in range(tries):
        stubs = [v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        E = set()
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (min(u, v), max(u, v)) in E:
                ok = False
                break
            E.add((min(u, v), max(u, v)))
        if ok:
            return sorted(E)
    return None


def degs(n, E):
    d = [0] * n
    for u, v in E:
        d[u] += 1
        d[v] += 1
    return d


def residual_ok(n, E, tri):
    d = degs(n, E)
    T = set(tri)
    for v in range(n):
        if v not in T and d[v] < 3:
            return False
    u, v, w = tri
    for x, y in ((u, v), (u, w), (v, w)):
        if (min(x, y), max(x, y)) in E:
            return False
    return True


def run_graph(n, E, label, out, tlimit=None):
    t0 = time.time()
    pl, tb, peak = pi_dp(n, E)
    res = eval_all_triples(n, pl, tb)
    dt = time.time() - t0
    mx = 0
    pos = []
    nres = 0
    for r in res:
        tri = (r["g"], r["a"], r["b"])
        if not residual_ok(n, E, tri):
            continue
        nres += 1
        if r["S"] > mx:
            mx = r["S"]
        if r["S"] > 0:
            pos.append(dict(tri=list(tri), S=r["S"]))
    row = dict(label=label, n=n, m=len(E), pi=len(pl), residual_triples=nres,
               maxS=mx, positives=len(pos), sec=round(dt, 2), edges=E)
    if pos:
        row["pos_examples"] = pos[:5]
        print("  POSITIVE!", json.dumps(row, ensure_ascii=False), flush=True)
    out.append(row)
    print(json.dumps({k: row[k] for k in ("label", "n", "m", "residual_triples", "maxS", "positives", "sec")},
                     ensure_ascii=False), flush=True)
    return row


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "small"
    out = []
    rng = random.Random(20251023)
    if which == "small":
        for n, trials in ((10, 5), (12, 4)):
            for t in range(trials):
                E = rand_regular(n, 3, rng)
                if E:
                    run_graph(n, E, f"cubic{n}_{t}", out)
        # 少量 4-正则/加边变体（m<=n+6 控制 DP 状态）
        for t in range(3):
            n = 12
            E = rand_regular(n, 3, rng)
            if not E:
                continue
            E = set(E)
            for _ in range(3):
                while True:
                    u, v = rng.sample(range(n), 2)
                    e = (min(u, v), max(u, v))
                    if e not in E:
                        E.add(e)
                        break
            run_graph(n, sorted(E), f"cubic12p3_{t}", out)
    json.dump(out, open(HERE / "r1514a_residual.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("total positives:", sum(r["positives"] for r in out))


if __name__ == "__main__":
    main()