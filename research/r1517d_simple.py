# -*- coding: utf-8 -*-
"""R1517d: simple graphs with m = 2n-4 (n=8..11): single-edge-flip matching census.

Question: GAP-60 identity holds; does the bipartite flip graph between (S,I) colorings and
the Delta-contributing bad colorings admit a perfect matching?  Which structural cases fail?
"""
import json, random, importlib.util

spec = importlib.util.spec_from_file_location("mt", "research/r1517b_matching.py")
mt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mt)


def rand_simple(n, m, rng):
    allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
    return rng.sample(allE, m)


def main():
    rng = random.Random(424242)
    rows = []
    stats = dict(inst=0, idfail=0, nontriv=0, nomatch=0, pp_pos=0, pp_pos_nomatch=0,
                 pp_zero=0, pp_zero_nomatch=0)
    for n in (8, 9, 10, 11):
        m = 2 * n - 4
        got = 0
        tries = 0
        while got < 60 and tries < 4000:
            tries += 1
            E = rand_simple(n, m, rng)
            r = mt.analyze_instance(n, E)
            if r["SI"] == 0 and r["bad3"] == 0:
                continue  # trivial instance: skip printing but count
            got += 1
            stats["inst"] += 1
            if r["ident"] != 0:
                stats["idfail"] += 1
            if r["PP"] > 0:
                stats["pp_pos"] += 1
                if r["matchSI"] != r["SI"]:
                    stats["pp_pos_nomatch"] += 1
            else:
                stats["pp_zero"] += 1
                if r["matchSI"] != r["SI"]:
                    stats["pp_zero_nomatch"] += 1
            if r["matchSI"] != r["SI"]:
                stats["nomatch"] += 1
            r["n"] = n
            rows.append(r)
            print("n", n, "SI", r["SI"], "bad3", r["bad3"], "PP", r["PP"], "PS", r["PS"],
                  "ident", r["ident"], "match", r["matchSI"], "fwd", r["fwd_deg_hist"],
                  "bwd", r["bwd_deg_hist"], flush=True)
        print("--- n", n, "tries", tries, flush=True)
    print("STATS", stats)
    json.dump(rows, open("research/r1517d_simple.json", "w"), indent=1)


if __name__ == "__main__":
    main()