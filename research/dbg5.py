import json
d=json.load(open("logs/r1624a_far_small.json"))
for r in d:
    print("n",r["n"],"G",r["G"],"EX",round(r["EX"],3),"M",[[round(x,4) for x in row] for row in r["M"]])
    pg=r["pg"]; print("  pg keys",list(pg.keys()),"mat[0..2]",pg["mat"][:3],"cnt[0..2]",pg["cnt"][:3],"N[0..2]",pg["N"][:3])
