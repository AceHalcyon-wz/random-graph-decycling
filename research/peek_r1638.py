import json
m=json.load(open('logs/r1650_m3.json')); r=json.load(open('logs/r1651_rate.json'))
print('M3 type',type(m)); print(json.dumps(m,indent=0)[:1200])
print('RATE keys',list(r) if isinstance(r,dict) else type(r))
print(json.dumps(r,indent=0)[:800])
