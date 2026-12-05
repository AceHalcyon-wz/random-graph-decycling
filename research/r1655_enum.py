import sys, json, random, time
sys.stdout.reconfigure(encoding='utf-8')
sys.setrecursionlimit(100000)

def rand_reg_simple(n, d, rng, tries=200000):
    N = n*d
    for _ in range(tries):
        stubs = [v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        adj = [0]*n
        ok = True
        for i in range(0, N, 2):
            u, v = stubs[i], stubs[i+1]
            if u == v or (adj[u] >> v) & 1:
                ok = False; break
            adj[u] |= 1 << v; adj[v] |= 1 << u
        if ok:
            return adj
    raise RuntimeError('reject too long')

def pf_check(adj, n, Bmask):
    # A = complement of B; G[A] must have every component with e=v
    A = [v for v in range(n) if not (Bmask >> v) & 1]
    idx = {v: i for i, v in enumerate(A)}
    k = len(A)
    parent = list(range(k))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    edges = 0
    for v in A:
        i = idx[v]
        nb = adj[v] & ~Bmask
        while nb:
            b = nb & -nb; u = b.bit_length()-1; nb ^= b
            if u > v:
                edges += 1
                ra, rb = find(i), find(idx[u])
                if ra != rb: parent[ra] = rb
    if edges != k:
        return False
    # every component e=v  (total e=v, so equivalent to: each comp e=v?)
    # check via per-component edge counts
    cnt_e = {}
    for v in A:
        i = idx[v]
        nb = adj[v] & ~Bmask
        while nb:
            b = nb & -nb; u = b.bit_length()-1; nb ^= b
            if u > v:
                cnt_e[find(i)] = cnt_e.get(find(i), 0) + 1
    cnt_v = {}
    for v in A:
        r = find(idx[v]); cnt_v[r] = cnt_v.get(r, 0) + 1
    for r in cnt_v:
        if cnt_e.get(r, 0) != cnt_v[r]:
            return False
    return True

def count_x(adj, n, m):
    xraw = 0; xpf = 0
    full = (1 << n) - 1
    # DFS independent sets of size exactly m, unordered
    def rec(start, chosen, cnt, cand):
        nonlocal xraw, xpf
        if cnt == m:
            xraw += 1
            if pf_check(adj, n, chosen): xpf += 1
            return
        if cnt + bin(cand).count('1') < m:
            return
        cc = cand
        while cc:
            b = cc & -cc; v = b.bit_length()-1; cc ^= b
            # choose v; new candidates = cc minus neighbours of v
            rec(v+1, chosen | b, cnt+1, cc & ~adj[v])
    rec(0, 0, 0, full)
    return xraw, xpf

def run(n, d, G, seed=12345, tlimit=None):
    assert (d*n) % (2*d-2) == 0
    k = (d*n)//(2*d-2); m = n - k
    assert d*m + k == (d*n)//2, (d*m, k, d*n)
    rng = random.Random(seed)
    t0 = time.time()
    sraw = 0; spf = 0; sraw2 = 0.0; spf2 = 0.0; hist = {}
    for g in range(G):
        adj = rand_reg_simple(n, d, rng)
        xr, xp = count_x(adj, n, m)
        sraw += xr; spf += xp; sraw2 += xr*xr; spf2 += xp*xp
        hist[(xr,xp)] = hist.get((xr,xp),0)+1
        if tlimit and time.time()-t0 > tlimit:
            print('  time limit at g=%d'%g, flush=True); G = g+1; break
    exr = sraw/G; exp_ = spf/G
    vr = sraw2/G - exr*exr
    vp = spf2/G - exp_*exp_
    out = dict(n=n, d=d, G=G, m=m, k=k, mean_xraw=exr, mean_xpf=exp_,
               var_xraw=max(vr,0.0), var_xpf=max(vp,0.0),
               sem_xraw=(max(vr,0.0)/G)**0.5, sem_xpf=(max(vp,0.0)/G)**0.5,
               ratio_raw=(sraw2/G)/(exr*exr)-1.0 if exr>0 else None,
               histsize=len(hist), top=sorted(hist.items(), key=lambda t:-t[1])[:4])
    print('  d=%d n=%2d G=%d m=%d  E[Xraw]=%.4f+-%.4f  E[Xpf]=%.5f+-%.5f  ratio_raw=%.4f  (%.1fs)'%(
        d,n,G,m,exr,out['sem_xraw'],exp_,out['sem_xpf'],out['ratio_raw'] if out['ratio_raw'] is not None else -1,time.time()-t0), flush=True)
    return out

if __name__ == '__main__':
    res = []
    jobs = [(16,5,600),(24,5,400),(15,6,1500),(20,6,600)]
    for (n,d,G) in jobs:
        res.append(run(n,d,G))
        json.dump(res, open('logs/r1655_enum.json','w'), indent=1)
    print('done')
