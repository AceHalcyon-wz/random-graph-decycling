"""R2000: K_n family via matrix-forest theorem with equitable partitions.

For a complete-graph contraction pattern with part sizes s (sum n), the multigraph
is the blow-up where parts i,j are joined by s_i*s_j parallel edges.  Its Laplacian
has eigenvalues s_i(n-s_i) (multiplicity s_i-1 each) plus the k eigenvalues of
Q = n*diag(s) - s s^T.  Hence
  Z = prod_i (1+t s_i(n-s_i))^{s_i-1} * prod_i (1+t n s_i) * (1 - t*sum_i s_i^2/(1+t n s_i)).
We compute the (BL+) bracket for K_n with e=(u,v), f=(v,w), g=(x,y) disjoint from u,v,w.
"""
import sympy as sp

t, n = sp.symbols('t n')

def Z_of_pattern(sizes):
    # sizes: list of part sizes, sum = n (symbolic)
    prod = sp.Integer(1)
    denom_sum = 0
    for s in sizes:
        prod *= (1 + t * n * s)
        denom_sum += sp.Rational(s * s) / (1 + t * n * s)
    return sp.simplify(prod * (1 - t * denom_sum))

def bracket_K(nval, sizes_Z, sizes_e, sizes_fg, sizes_g, sizes_ef, sizes_efg):
    subs = {n: nval}
    Z = sp.expand(Z_of_pattern(sizes_Z).subs(subs))
    Ze = sp.expand(Z_of_pattern(sizes_e).subs(subs))
    Zf = Ze
    Zfg = sp.expand(Z_of_pattern(sizes_fg).subs(subs))
    Zg = sp.expand(Z_of_pattern(sizes_g).subs(subs))
    Zef = sp.expand(Z_of_pattern(sizes_ef).subs(subs))
    Zefg = sp.expand(Z_of_pattern(sizes_efg).subs(subs))
    Br = sp.expand(Ze * Zfg + Zf * Zfg - Zg * Zef - Z * Zefg)
    return sp.Poly(Br, t)

def coeffs(poly):
    c = poly.all_coeffs()[::-1]
    return [int(x) for x in c]

def nonneg(c):
    return all(x >= 0 for x in c)

# pattern: e merges u,v (size2); f merges v,w (size2); g merges x,y (size2)
# e,f share v: merging e,f gives size 3.
# n vertices: u,v,w,x,y + (n-5) others. Requires n>=5.
for nv in range(5, 13):
    rest = nv - 5
    # sizes lists: parts of size >=2 listed, then singletons count = n - sum(sizes)
    def sizes(merged):
        parts = []
        used = set()
        for grp in merged:
            parts.append(len(grp))
            used |= set(grp)
        singles = nv - sum(parts)
        return parts + [1] * singles
    Z   = sizes([])
    Z_e = sizes([{'u', 'v'}])
    Z_fg= sizes([{'v', 'w'}, {'x', 'y'}])   # careful: f merges v,w; g merges x,y
    Z_g = sizes([{'x', 'y'}])
    Z_ef= sizes([{'u', 'v', 'w'}])
    Z_efg = sizes([{'u', 'v', 'w'}, {'x', 'y'}])
    # NOTE: in the bracket, "Z_f" must merge v,w (same as Z_e by symmetry), and Z_fg merges f and g.
    Br = bracket_K(nv, Z, Z_e, Z_fg, Z_g, Z_ef, Z_efg)
    c = coeffs(Br)
    print('n=%d: deg %d, nonneg %s, coeffs %s' % (nv, Br.degree(), nonneg(c), c[:10]))
