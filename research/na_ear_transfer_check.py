# -*- coding: utf-8 -*-
"""验证「加耳转移恒等式」。

设 H' = H + 耳 P（端点 p,q，内部点全新）。对状态 sigma = {p,q,u,v,a,b} 在 J 中的分区：
  N_sigma(H') = [(1+t)^{m_P} - t^{m_P} 1[p~sigma q]] N_sigma(H)
                + t^{m_P} * sum_{sigma' : merge_{pq}(sigma')=sigma} 1[p~!=_sigma' q] N_sigma'(H)
本脚本在 H=C_4（u=0,a=1,v=2,b=3）、p=0,q=2、耳 = 0-x-2 上逐状态核对。
"""
import itertools, sympy as sp


def forests(n, edges):
    out = []
    for mask in range(1 << len(edges)):
        p = list(range(n)); ok = True
        for i, (x, y) in enumerate(edges):
            if mask >> i & 1:
                while p[x] != x: x = p[x]
                while p[y] != y: y = p[y]
                if x == y: ok = False; break
                p[x] = y
        if ok: out.append(mask)
    return out


def partition_of(n, edges, mask, special):
    p = list(range(n))
    for i, (x, y) in enumerate(edges):
        if mask >> i & 1:
            while p[x] != x: x = p[x]
            while p[y] != y: y = p[y]
            if x != y: p[x] = y
    def find(z):
        while p[z] != z: z = p[z]
        return z
    blocks = {}
    for s in special:
        blocks.setdefault(find(s), []).append(s)
    return tuple(sorted(tuple(sorted(v)) for v in blocks.values()))


def N_by_state(n, edges, special, t):
    d = {}
    for mask in forests(n, edges):
        sig = partition_of(n, edges, mask, special)
        d[sig] = d.get(sig, 0) + t ** bin(mask).count('1')
    return d


def merge(pairs, sig, a, b):
    """把 sig 中 a 所在块与 b 所在块合并"""
    out = []
    blk = None
    for s in sig:
        if a in s and b in s: return sig
        if a in s or b in s:
            blk = (blk or ()) + s
        else:
            out.append(s)
    out.append(tuple(sorted(blk)))
    return tuple(sorted(out))


def main():
    t = sp.symbols('t')
    H = [(0, 1), (1, 2), (2, 3), (3, 0)]          # C_4
    Hp = H + [(0, 4), (4, 2)]                     # + 耳 0-4-2
    special = [0, 1, 2, 3]                        # u,a,v,b （p=u=0, q=v=2）
    mP = 2
    NH = N_by_state(4, H, special, t)
    NHp = N_by_state(5, Hp, special, t)
    states = sorted(set(NH) | set(NHp))
    bad = 0
    for sig in states:
        # S = P 总是离开本状态（p~q 时被禁，p≁q 时并入 merge(sig)），故系数对一切 sig 相同
        pred = ((1 + t) ** mP - t ** mP) * NH.get(sig, 0)
        for other in states:                      # 前像：0/2 分属不同块、并起来恰得 sig
            if any((0 in s and 2 in s) for s in other):
                continue
            if merge(None, other, 0, 2) == sig:
                pred += t ** mP * NH.get(other, 0)
        got = NHp.get(sig, 0)
        if sp.expand(pred - got) != 0:
            bad += 1
            print('MISMATCH', sig, 'pred=', pred, 'got=', got)
    print(f'H=C4(4 edge) + 耳(2 edge), m_P={mP}: 状态数={len(states)}, 失配={bad}')
    print('恒等式成立:', bad == 0)


if __name__ == '__main__':
    main()
