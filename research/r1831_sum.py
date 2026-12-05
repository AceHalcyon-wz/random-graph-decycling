# -*- coding: utf-8 -*-
import json,sys
sys.stdout.reconfigure(encoding='utf-8')
pred=json.load(open('logs/r1832_pred.json'))
rows=[json.loads(L) for L in open('logs/r1831_rpf.jsonl')]
print('%3s %3s %3s %8s %6s | %-28s %-22s %s'%('d','n','k','nsamp','npf','lamA_pf meas [pred | noBB]','lamAB_pf meas [noBB]','Rpf meas/pred'))
for r in rows:
    d=str(r['d']); n=str(r['n'])
    p=pred.get(d,{}).get(n,{})
    pl=p.get('lamA_pf',float('nan')); fin=p.get('lamA',float('nan')); ab=p.get('AB',float('nan'))
    dev=(r['lamA_pf']-pl)
    print('%3d %3d %3d %8d %6d | %.4f (pred %.4f dev %+.4f | %.4f) | %.4f (noBB %.4f d %+.3f) | %.3f+-%.3f / %.3f'%(
        r['d'],r['n'],r['k'],r['nsamp'],r['npf'],r['lamA_pf'],pl,dev,fin,r['lamAB_pf'],ab,r['lamAB_pf']-ab,r['Rpf_meas'],r['Rpf_sem'],r['rate_pred']))
