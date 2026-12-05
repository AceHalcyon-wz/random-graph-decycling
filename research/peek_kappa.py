import json,sys
sys.stdout.reconfigure(encoding='utf-8')
for f in ['logs/r1628h_kappa_d4.json','logs/r1628g_far_split.json']:
    try:
        d=json.load(open(f))
        print(f, type(d).__name__)
        if isinstance(d,dict):
            k=list(d.keys())[:3]; print(' keys',list(d.keys())[:8])
            v=d[k[0]]; print(' sample',k[0],json.dumps(v)[:400] if isinstance(v,dict) else v)
        else:
            print(' len',len(d)); print(' sample',json.dumps(d[0])[:400])
    except Exception as e: print(f,'ERR',e)
