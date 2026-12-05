
import json, math, sys, time
sys.stdout.reconfigure(encoding='utf-8')
D = json.load(open('logs/r2089_classes.json', encoding='utf-8'))
print('keys', list(D.keys()))
for k,z in D.items():
    print(k, [x for x in z.keys()][:6])
    print(' sample row keys', list(z['rows'][0].keys()))
    break
