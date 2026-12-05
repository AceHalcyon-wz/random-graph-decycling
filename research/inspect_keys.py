import json,sys
sys.stdout.reconfigure(encoding='utf-8')
for f in ['logs/r1629a_geo.json','logs/r1628h_kappa_d4.json','logs/r1632c_stats.json','logs/r1631g_hi_table.json','logs/r1631g_farCpf.json','logs/r1631f_geo_hi.json']:
    d=json.load(open(f))
    print(f,'type',type(d).__name__)
    if isinstance(d,dict):
        ks=list(d.keys())[:6]; print('  keys',ks)
        v=d[ks[0]]
        print('  sample',type(v).__name__, (list(v.keys())[:14] if isinstance(v,dict) else v))
