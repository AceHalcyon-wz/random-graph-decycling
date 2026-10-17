# -*- coding: utf-8 -*-
"""验证「并联合成（2-端口）的态向量双线性恒等式」。

设 N1,N2 恰共享两顶点 {p,q}，其余顶点/边互异；S = {p,q,u,v,a,b}。
对并联合成 H 的森林 F = F1 ⊔ F2，唯一可能的环 = 同时存在 p-q 通路于两侧
  ⟹  Z_σ(N1∥N2) = Σ_{σ1,σ2 : join(σ1,σ2)=σ, ¬(p~q in both)} N_{σ1}(N1) N_{σ2}(N2)
本脚本在一小例上逐状态核对（精确有理数）。
"""
import sympy as sp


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


def part_struct(n, edges, mask):
    p = list(range(n))
    for i, (x, y) in enumerate(edges):
        if mask >> i & 1:
            while p[x] != x: x = p[x]
            while p[y] != y: y = p[y]
            if x != y: p[x] = y
    def f(z):
        while p[z] != z: z = p[z]
        return z
    return f


def N_by_state(n, edges, special, t):
    d = {}
    for mask in forests(n, edges):
        f = part_struct(n, edges, mask)
        blk = {}
        for s in special:
            blk.setdefault(f(s), []).append(s)
        sig = tuple(sorted(tuple(sorted(v)) for v in blk.values()))
        d[sig] = d.get(sig, 0) + t ** bin(mask).count('1')
    return d


def join_sig(s1, s2, ports):
    """把两个分区在 ports 上合并（ports=(p,q) 两侧同名）"""
    p, q = ports
    parent = {}
    def fp(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    def un(a, b):
        ra, rb = fp(a), fp(b)
        if ra != rb: parent[ra] = rb
    for sig in (s1, s2):
        for b in sig:
            for x in b[1:]:
                un(b[0], x)
    out = {}
    for sig in (s1, s2):
        for b in sig:
            out.setdefault(fp(b[0]), []).extend(list(b))
    return tuple(sorted(tuple(sorted(set(v))) for v in out.values()))


def sig_of(n, edges, mask, special):
    return N_by_state.__wrapped__ if False else None


def state_of(f, special):
    blk = {}
    for s in special:
        blk.setdefault(f(s), []).append(s)
    return tuple(sorted(tuple(sorted(v)) for v in blk.values()))


def main():
    t = sp.symbols('t')
    # S = {p,q,u,v,a,b} = {0,1,2,3,4,5}; N1: 0-2-3-4-5-1 (含 4 终端); N2: 0-6-1 (新点 6)
    N1e = [(0, 2), (2, 3), (3, 4), (4, 5), (5, 1)]
    N2e = [(0, 6), (6, 1)]
    ports = (0, 1)
    S1 = [0, 1, 2, 3, 4, 5]
    S2 = [0, 1]
    # 并联合成图：顶点 0..6，边 = N1 ∪ N2
    He = N1e + N2e
    nH = 7
    NH = N_by_state(nH, He, S1, t)
    d1 = N_by_state(6, N1e, S1, t)
    d2 = N_by_state(7, N2e, S2, t)
    # 预测
    pred = {}
    for s1, v1 in d1.items():
        for s2, v2 in d2.items():
            p1 = any(0 in b and 1 in b for b in s1)
            p2 = any(0 in b and 1 in b for b in s2)
            if p1 and p2:
                continue
            sig = join_sig(s1, s2, ports)
            pred[sig] = pred.get(sig, 0) + v1 * v2
    states = sorted(set(NH) | set(pred))
    bad = 0
    for sig in states:
        if sp.expand(pred.get(sig, 0) - NH.get(sig, 0)) != 0:
            bad += 1
            if bad <= 3:
                print('MISMATCH', sig, 'pred=', pred.get(sig, 0), 'got=', NH.get(sig, 0))
    print(f'状态数={len(states)}  失配={bad}  (N1={len(N1e)}边, N2={len(N2e)}边)')
    print('并联合成恒等式成立:', bad == 0)


if __name__ == '__main__':
    main()
