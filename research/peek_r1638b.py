import json,sys
sys.stdout.reconfigure(encoding='utf-8')
r=json.load(open('logs/r1651_rate.json'))
print(type(r), list(r)[:12] if isinstance(r,dict) else len(r))
print(json.dumps(r,indent=1,ensure_ascii=False)[:1500])
