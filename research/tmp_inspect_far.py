
import json,glob,os
fs=sorted(glob.glob('logs/r1624a_far*.json'))
print(len(fs))
f=[p for p in fs if 'd3' not in p][0]
print(f)
d=json.load(open(f))
print(type(d), len(d))
r=d[0]
print(sorted(r.keys()))
print({k:(r[k] if not isinstance(r[k],(list,dict)) else ('list-'+str(len(r[k])) if isinstance(r[k],list) else 'dict')) for k in r})
pg=r.get('pg')
print(type(pg), sorted(pg.keys())[:5] if isinstance(pg,dict) else None)
