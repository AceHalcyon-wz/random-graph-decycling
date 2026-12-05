import sys
sys.stdout.reconfigure(encoding="utf-8")
p="research/r1639c_intanalyze.py"
s=open(p,encoding="utf-8").read()
old="""        n=d["n"]; rows=d["rows"]
        out.setdefault(n,[]).extend(rows)"""
new="""        n=d["n"]; rows=d["rows"]
        tag=os.path.basename(p).replace(".json","")
        for r in rows: r["tag"]=tag
        out.setdefault(n,[]).extend(rows)"""
assert old in s; s=s.replace(old,new)
old2="""def graph_traj(rows):
    g={}
    for r in rows: g.setdefault(r["gi"],[]).append(r)"""
new2="""def graph_traj(rows):
    g={}
    for r in rows: g.setdefault((r.get("tag",""),r["gi"]),[]).append(r)"""
assert old2 in s; s=s.replace(old2,new2)
open(p,"w",encoding="utf-8").write(s); print("patched: graph identity = (file, gi)")
