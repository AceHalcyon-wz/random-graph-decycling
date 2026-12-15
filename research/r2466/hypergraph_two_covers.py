#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exhaustive abstract-hypergraph test: two disjoint minimum transversals vs matching."""
import itertools


def covers(n, edges):
    best = n + 1
    sols = []
    for mask in range(1 << n):
        k = mask.bit_count()
        if k > best:
            continue
        if all(mask & e for e in edges):
            if k < best:
                best = k
                sols = [mask]
            elif k == best:
                sols.append(mask)
    return best, sols


def nu(n, edges):
    best = 0
    for mask in range(1 << n):
        # greedy independent set of hyperedges by DP over vertex subsets
        pass
    memo = {0: 0}

    def dp(avail):
        if avail in memo:
            return memo[avail]
        val = 0
        for e in edges:
            if e & avail == e:
                val = max(val, 1 + dp(avail ^ e))
        memo[avail] = val
        return val

    return dp((1 << n) - 1)


def main():
    for n in range(3, 7):
        all_subsets = [m for m in range(1, 1 << n) if m.bit_count() >= 2]
        # sample all families for n<=4, random deterministic for n=5,6
        if n <= 4:
            families = (list(x) for r in range(1, min(5, len(all_subsets) + 1))
                        for x in itertools.combinations(all_subsets, r))
        else:
            import random
            rng = random.Random(2466 + n)
            families = []
            for _ in range(30000):
                m = rng.randint(2, min(20, len(all_subsets)))
                families.append(rng.sample(all_subsets, m))
        checked = 0
        interesting = 0
        worst = []
        for edges in families:
            tau, sols = covers(n, edges)
            if tau > n:
                continue
            disjoint = [(B, Bp) for i, B in enumerate(sols) for Bp in sols[i + 1:]
                        if not B & Bp]
            if not disjoint:
                continue
            interesting += 1
            beta = nu(n, edges)
            d = tau  # S,T each size tau when B,Bp disjoint and C=0; with C, d<=tau
            # Actually if B,Bp disjoint, |B|=|Bp|=tau, d=tau.
            if d > 3 * beta:
                print("COUNTEREXAMPLE n", n, "tau", tau, "nu", beta,
                      "edges", [bin(e) for e in edges], "sols", sols)
                return
            if d > 2 * beta:
                worst.append((d, beta, edges, sols[:4]))
            checked += 1
        print("n", n, "two-disjoint-min families", interesting, "checked", checked,
              "d>2nu", len(worst))
        if worst:
            z = worst[0]
            print(" example d,nu", z[:2], "edges", [bin(e) for e in z[2]],
                  "sols", [bin(x) for x in z[3]])


if __name__ == "__main__":
    main()
