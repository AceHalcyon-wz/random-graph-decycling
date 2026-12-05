# -*- coding: utf-8 -*-
# r1620c_paired_low.py : extend the PAIRED (same-graph) estimator of r1620b_paired.py to n=12,15
# so that the structural-layer deficit delta_eff(n)=1-ratio_pf/ratio_e has a uniform paired series.
import sys, json
sys.path.insert(0, 'research')
import r1620b_paired as M

def main():
    rng = M.Rng(5150)
    out = {}
    for (n, G) in [(12, 1200), (15, 900)]:
        r0 = M.run(n, G, rng)
        out['n%d' % n] = r0
        print('n=%d k=%d G=%d EX_e=%.2f ratio_e=%.5f+-%.5f | EX_pf=%.2f ratio_pf=%.5f+-%.5f | delta_eff=%.5f+-%.5f  %.0fs'
              % (n, r0['k'], r0['graphs'], r0['EX_e'], r0['ratio_e'], r0['se_e'], r0['EX_pf'], r0['ratio_pf'], r0['se_pf'],
                 r0['delta_eff'], r0['se_delta'], r0['secs']), flush=True)
        print('   deficit per-r: ' + ' '.join('%d:%+.4f' % (r, v['deficit']) for r, v in sorted(r0['prof'].items()) if v['deficit'] is not None), flush=True)
    print('JSON_BEGIN'); print(json.dumps(out)); print('JSON_END')

if __name__ == '__main__':
    main()
