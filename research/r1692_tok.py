r"""r1692_tok.py : tokens for R1643 (j=7/8 ladder extension).
usage: r1692_tok.py        reads logs/r1690_u78an.json + logs/r1689_*.json -> logs/r1692_tok.json
"""
import json, math
import numpy as np

def matrank(A, tol=1e-9):
    A = np.asarray(A, float)
    if A.size == 0: return 0
    A = A - A.mean(axis=0)
    s = np.linalg.svd(A, compute_uv=False)
    if s.size == 0 or s[0] == 0: return 0
    return int((s > tol * s[0]).sum())

def scale(A):
    A = np.asarray(A, float)
    if A.ndim == 1: A = A[:, None]
    sd = A.std(axis=0); sd[sd == 0] = 1.0
    return (A - A.mean(axis=0)) / sd

def umin(j):
    u = 2
    while u * (u - 1) // 2 < j: u += 1
    return u

def possible(d, n, j):
    lo = umin(j); hi = min(2 * j, n); out = []
    for u in range(lo, hi + 1):
        if j <= min(u * (u - 1) // 2, (d * u) // 2): out.append(u)
    return out

def main():
    fams = [('d4n15', 'logs/r1689_d4_n15.json'), ('d3n16', 'logs/r1689_d3_n16.json'), ('d4n18', 'logs/r1689_d4_n18.json')]
    an = {a['path']: a for a in json.load(open('logs/r1690_u78an.json'))}
    tok = {}
    ladder_rows = {}
    hier = {}
    cens = {}
    for key, path in fams:
        d = json.load(open(path)); n = d['n']; k = d['k']; G = len(d['rows']); dd = d['d']
        A = an[path]
        ladder_rows[key] = dict(d=dd, n=n, k=k, G=G, m=d['m'], chk=A['chk_max'], rank_coords=A['rank_coords'])
        rows = []
        for L in A['ladder']:
            j = L['j']
            poss = possible(dd, n, j)
            obs = L['eff']
            inposs = [u for u in obs if u in poss]
            rows.append(dict(j=j, ncol=L['ncols'], nstruct=len(poss), neff=L['neff'], rank=L['rank'],
                             bound3=len(poss) - 3, bound3eff=L['bound3'], bound2=L['bound2'], inter=L['inter'],
                             min_extra=L['rank'] - L['inter'], relE=L['rel_E_on_coords'],
                             closure=None if L['best_closure'] is None else [L['best_closure']['size'], L['best_closure']['comb']],
                             poss=poss, obs_extra=[u for u in obs if u not in poss]))
        ladder_rows[key]['rows'] = rows
        cens[key] = dict(nstruct=[len(possible(dd, n, j)) for j in range(1, 9)],
                         neff=[r['neff'] for r in rows], rank=[r['rank'] for r in rows],
                         bound=[len(possible(dd, n, j)) - 3 for j in range(1, 9)])
        F = np.array([r['F'] for r in d['rows']], float)
        mean = F.mean(axis=0); sd = F.std(axis=0, ddof=1)
        hier[key] = dict(mean=[float(x) for x in mean], rel=[float(s / m) for s, m in zip(sd, mean)])
        # coefficient tables j=7,8
        tabs = A['tabs']
    tok['ladder'] = ladder_rows
    tok['census'] = cens
    tok['hier'] = hier
    json.dump(tok, open('logs/r1692_tok.json', 'w'))
    for key in ladder_rows:
        L = ladder_rows[key]
        print('=== %s d=%d n=%d m=%d k=%d G=%d chk=%g rank_coords=%d' % (key, L['d'], L['n'], L['m'], L['k'], L['G'], L['chk'], L['rank_coords']))
        print('   j nstruct neff rank b3 b3eff b2 inter minextra closure  relE      extra_obs')
        for r in L['rows']:
            print('  %2d %6d %4d %4d %3d %5d %3d %5d %7d  %-18s %9.2e %s' % (r['j'], r['nstruct'], r['neff'], r['rank'],
                  r['bound3'], r['bound3eff'], r['bound2'], r['inter'], r['min_extra'],
                  '-' if r['closure'] is None else 'size%d%s' % (r['closure'][0], r['closure'][1]),
                  r['relE'], r['obs_extra']))
        print('  Fmean=%s' % ' '.join('%.4g' % x for x in hier[key]['mean']))
        print('  std/mean=%s' % ' '.join('%.2e' % x for x in hier[key]['rel']))
    print('WROTE logs/r1692_tok.json')

if __name__ == '__main__':
    main()
