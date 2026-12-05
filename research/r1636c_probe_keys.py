import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
E = json.load(open("logs/r1634b_ext.json"))
D = E["T+6l"]
print(type(D))
if isinstance(D, dict):
    print(list(D)[:6])
    k0 = list(D)[0]; print("sample", k0, str(D[k0])[:300])
