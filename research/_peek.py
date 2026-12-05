import json,os
for f in ["r1533a_bad.json","r1535a_extended.json","r1537c_multivar.json","r1535b_base.json","r1536b_base_rules.json"]:
    p=os.path.join("research",f)
    try:
        d=json.load(open(p))
    except Exception as e:
        print(f,"ERR",e); continue
    s=json.dumps(d,ensure_ascii=False)
    print("==",f,len(s))
    print(s[:1500])
